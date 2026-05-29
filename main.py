import argparse
import configparser
import pandas as pd
import pickle
import os
from rich.progress import Progress
from pyteomics import mass

import logging
from rich.logging import RichHandler

from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

import spec_util
import modify_util
import spec_cache_util
import spec_match_util
import ion_util
import ms2_match_util

# 主要思路
# 先过滤出所有的轻标肽段
# 对于每个肽段，生成其母离子同位素峰簇
# 然后枚举C原子重标的比例，生成多组同位素峰簇
# 然后在MS1比较，那个峰簇匹配更好
# 这样就生成了所有的轻标和对应的重标信息了


# NOTE: 多进程，处理这一行的数据
def multiprocess_row(row, mz_array, intensity_array,
                     modification_map,
                     abundance_threshold,
                     modification_composition,
                     light_spec_array,
                     candidate_array, tol_ppm
                     ):
    """对单条轻标 PSM 同时跑 fullP 与 zeroP 两套打分.

    输出共享字段 (3):
        abundance        - 序列里 P 残基个数
        light_match_len  - 轻标谱图中实测匹配到的 b/y 离子数
        strategy         - 'distinct' (P>0 两策略不同) / 'shared' (P=0 两策略等价)

    输出 fullP_* / zeroP_* 各 9 字段:
        n_candidates / ms1_score / ms1_cos / expected_heavy_mz / ms2_cos /
        heavy_match_len / heavy_spec_id / actual_heavy_mz / mz_delta

    P == 0 时, fullP 与 zeroP 数学上完全相同 (没 P 可重标),
    strategy='shared', 只填 fullP_* 这一组, zeroP_* 全部 None,
    避免下游统计重复计数.
    """
    sequence = row['Sequence']
    charge = row['Charge']
    modification = row['Modification']

    # 轻标母离子实测 m/z (selected ion m/z, 已除过 charge)
    light_mz = light_spec_array[2]
    try:
        charge_int = int(charge)
    except (TypeError, ValueError):
        charge_int = 1
    charge_int = max(charge_int, 1)

    p_count = sequence.count('P')

    # ── 共享字段 ────────────────────────────────────────────────
    row['abundance'] = p_count
    row['strategy'] = 'distinct' if p_count > 0 else 'shared'

    # ── 计算轻标 b/y (两策略共用) ───────────────────────────────
    light_b_ions, light_y_ions = ion_util.calc_b_y_ions(
        sequence, modification, modification_map, charge, True)
    light_theo = light_b_ions + light_y_ions

    # ── 局部 helper: 对一个策略 (fullP 或 zeroP) 跑完整打分 ──
    def _score_strategy(include_p_shift):
        # SILAC m/z 偏移
        silac_shift_mz = (
            ion_util.silac_add(sequence) +
            (p_count * 6.013813 if include_p_shift else 0.0)
        ) / charge_int

        # ms1 同位素分布 + ms1 打分
        heavy_iso = spec_util.calc_peptide_isotopic_mass(
            sequence, modification, charge, abundance_threshold,
            modification_composition, include_p_shift=include_p_shift)
        abundance_result = spec_match_util.match_isotopic_pattern(
            mz_array, intensity_array, heavy_iso, tol_ppm=tol_ppm)
        if abundance_result:
            _, ms1_score, ms1_cos = abundance_result[0]
        else:
            ms1_score, ms1_cos = None, None

        # 重标 b/y 离子 (按策略)
        b_ions, y_ions = ion_util.calc_b_y_ions(
            sequence, modification, modification_map, charge, False,
            include_p_shift=include_p_shift)
        heavy_theo = b_ions + y_ions

        # 候选窗口 (相对实测轻标 m/z, 偏移单位 Da)
        # min = max(0, silac_shift_mz - 10), max = silac_shift_mz + 10
        # 用 candidate_array 中已经预过滤过的合集再按策略各自窗口过滤
        win_min = max(0.0, silac_shift_mz - 10.0)
        win_max = silac_shift_mz + 10.0
        if light_mz is not None:
            mz_lo = light_mz + win_min
            mz_hi = light_mz + win_max
            local_candidates = {
                sid: spec for sid, spec in candidate_array.items()
                if spec[2] is not None and mz_lo <= spec[2] <= mz_hi
            }
        else:
            local_candidates = candidate_array

        # ms2 打分
        light_match_len, candidate_results = ms2_match_util.match_ms2_pattern(
            light_theo, heavy_theo,
            light_spec_array, local_candidates, tol_ppm)

        expected_heavy_mz = (
            light_mz + silac_shift_mz if light_mz is not None else None
        )

        out = {
            'n_candidates': len(candidate_results),
            'ms1_score': ms1_score,
            'ms1_cos': ms1_cos,
            'expected_heavy_mz': expected_heavy_mz,
        }
        if candidate_results:
            best = candidate_results[0]
            heavy_spec_id = best['spec_id']
            actual_heavy_mz = (
                local_candidates[heavy_spec_id][2]
                if heavy_spec_id in local_candidates else None
            )
            if expected_heavy_mz is not None and actual_heavy_mz is not None:
                mz_delta = actual_heavy_mz - expected_heavy_mz
            else:
                mz_delta = None
            out.update({
                'ms2_cos': best['ms2_cos'],
                'heavy_match_len': best['heavy_match_len'],
                'heavy_spec_id': heavy_spec_id,
                'actual_heavy_mz': actual_heavy_mz,
                'mz_delta': mz_delta,
            })
        else:
            out.update({
                'ms2_cos': None,
                'heavy_match_len': None,
                'heavy_spec_id': None,
                'actual_heavy_mz': None,
                'mz_delta': None,
            })
        return light_match_len, out

    def _empty_strategy_block():
        return {
            'n_candidates': None,
            'ms1_score': None,
            'ms1_cos': None,
            'expected_heavy_mz': None,
            'ms2_cos': None,
            'heavy_match_len': None,
            'heavy_spec_id': None,
            'actual_heavy_mz': None,
            'mz_delta': None,
        }

    # ── fullP 总要算 (P=0 时它即代表 zeroP) ─────────────────────
    full_light_match_len, full_block = _score_strategy(include_p_shift=True)

    # ── zeroP: 只在 P > 0 时单独算; P=0 时填空 (strategy='shared') ──
    if p_count > 0:
        zero_light_match_len, zero_block = _score_strategy(
            include_p_shift=False)
    else:
        zero_light_match_len = full_light_match_len
        zero_block = _empty_strategy_block()

    # 两策略的 light_match_len 计算理论上同一组 light b/y (轻标无 SILAC),
    # 实际应当一致; 取 fullP 端作为代表写入共享字段, 但若不一致则取较大者
    # 防止偶发数值差导致信息丢失.
    row['light_match_len'] = max(full_light_match_len, zero_light_match_len)

    # 写入 fullP_* / zeroP_* 字段
    for k, v in full_block.items():
        row['fullP_' + k] = v
    for k, v in zero_block.items():
        row['zeroP_' + k] = v

    return row


def handle_peptide(pfind_filered_path, abundance_threshold,
                   modificationParser,
                   spec_cache, check_point_file,
                   retent_time_rol, mass_rol,
                   tol_ppm
                   ):

    logging.info("处理 {} 文件".format(pfind_filered_path))
    # 读取文件
    df = pd.read_csv(pfind_filered_path, sep='\t')

    # 筛选出轻标的行
    df = spec_util.filter_label_light(df)

    # 把所有轻标 ms2 scan_id 注册到 spec_cache，
    # 这样 get_spectra_near_scan_id 才能真正跳过其他轻标 ms2 谱图，
    # 避免重标候选里混入其他轻标 PSM。
    for _, row in df.iterrows():
        spec_filename, ms2id = (
            spec_util.pFind_Filtered_FileName_to_scanid_filename(
                row['File_Name']))
        spec_cache.add_light_ms2_spec(ms2id, spec_filename)

    # 处理checkPoint
    if os.path.exists(check_point_file):
        with open(check_point_file, 'rb') as f:
            # 是一个列表，每个元素是一个 dict（或 pd.Series.to_dict()）
            processed_rows = pickle.load(f)
    else:
        processed_rows = []

    # 生成已处理的ID集合用于快速判断是否重复
    processed_ids = set(
        row['File_Name'] for row in processed_rows
    )

    # 设置每多少个结点保存一次
    check_point_save_every = 200000
    check_point_count = 0

    # NOTE: 这里开始，进行多进程优化
    # 考虑清楚一些事情
    # 从specache之后的进行计算加入多进程
    # 结果返回 row,row_id

    # 使用 rich 进度条
    with Progress() as progress:
        rich_task_progress = progress.add_task(
            "[cyan]Processing...", total=len(df))

        logging.info("所有任务: {} ,加载的任务 {}".format(len(df), len(processed_ids)))

        multiprocess_tasks = []

        # 遍历每一行数据，提取序列、母离子质量和修饰，进行计算
        for _, row in df.iterrows():
            filename = row['File_Name']
            modification = row['Modification']
            sequence = row['Sequence']
            charge = row['Charge']

            # NOTE: 由于本地没有存储全部文件，所以在本地运行是需要加上过滤条件
            # if not filename.startswith("LUMOS2_20230109_XP_DJL_1."):
            #     continue

            # 计算出当前row对应的唯一id，如果出现过就不进行处理
            row_id = row['File_Name']

            # 跳过处理，之前处理过
            if row_id in processed_ids:
                progress.update(rich_task_progress,
                                advance=1)
                continue

            # 输出seq信息，用于调试
            # logging.info("handle file_name:{} seq: {} charge: {} modify: {}".format(
            #     filename, sequence, charge, modification))

            # 跳过处理，跳过不支持的修饰
            if spec_util.check_modify(modification, modificationParser):
                progress.update(rich_task_progress,
                                advance=1)
                continue

            # 计算出修饰的成分
            modification_composition = spec_util.modification_to_compositon(
                modification, modificationParser)

            # 计算出修饰的成分
            modification_map = spec_util.modification_to_compositon_map(
                modification, modificationParser)

            # 从文件名中获得谱图号和谱图文件名
            spec_filename, ms2id = (
                spec_util.pFind_Filtered_FileName_to_scanid_filename(filename))

            # 获得这个对应的ms1谱图
            ms1_id, spec = spec_cache.get_ms1spectrum_by_ms2scan_id(
                ms2id, spec_filename)

            # 数据异常时跳过本行，避免下面 spec['m/z array'] 崩溃
            if spec is None:
                logging.warning(
                    "找不到 {} scan={} 对应的 ms1 谱图，跳过该 PSM".format(
                        spec_filename, ms2id))
                progress.update(rich_task_progress, advance=1)
                continue

            # 根据上面获得的spec谱图和 all_abundance_isotopic 进行 谱图match
            mz_array = spec['m/z array']
            intensity_array = spec['intensity array']

            # 理论重标 m/z 偏移:
            #   fullP_shift = (K+R + 全 P) / charge   ← 上限基准
            #   zeroP_shift = (K+R)        / charge   ← 下限基准 (P 不重标时偏移更小)
            # 因为 fullP_shift ≥ zeroP_shift, 候选窗口必须覆盖两侧 ±10 Da 的并集:
            #   min = max(0, zeroP_shift - 10)
            #   max = fullP_shift + 10
            # multiprocess_row 内部会按各自策略再细分到 fullP / zeroP 候选.
            try:
                charge_int = int(charge)
            except (TypeError, ValueError):
                charge_int = 1
            charge_int = max(charge_int, 1)
            n_P = sequence.count('P')
            kr_shift = ion_util.silac_add(sequence) / charge_int
            zero_p_shift = kr_shift
            full_p_shift = (
                ion_util.silac_add(sequence) +
                n_P * 6.013813
            ) / charge_int

            # 候选 ms2 母离子 m/z 窗口 (并集):
            #   [max(light_mz, light_mz + zero_p_shift - 10),
            #    light_mz + full_p_shift + 10]
            # 下限做 max(0, ...) 是因为重标永远 >= 轻标, 防止下限滑到轻标以下.
            min_mz_offset = max(0.0, zero_p_shift - 10.0)
            max_mz_offset = full_p_shift + 10.0

            # 获得相邻的扫描
            target_spec, near_spec = spec_cache.get_spectra_near_scan_id(
                scan_id=int(ms2id),
                file_name=spec_filename,
                min_mz_offset=min_mz_offset,
                max_mz_offset=max_mz_offset,
                window=retent_time_rol)

            # 添加所有候选的肽段
            candidate_array = {}

            # 先记录轻标的谱图
            light_spec_array = (
                target_spec['m/z array'], target_spec['intensity array'],
                (target_spec['precursorList']['precursor'][0]
                 ['selectedIonList']['selectedIon'][0].get(
                    'selected ion m/z'))
            )

            # 记录其他谱图
            for spec in near_spec:
                candidate_array[spec['id']] = (
                    spec['m/z array'], spec['intensity array'],
                    (spec['precursorList']['precursor'][0]
                     ['selectedIonList']['selectedIon'][0].get(
                        'selected ion m/z'))
                )

            # 记录在task数组中
            multiprocess_tasks.append((row, mz_array, intensity_array,
                                       modification_map,
                                       abundance_threshold,
                                       modification_composition,
                                       light_spec_array, candidate_array,
                                       tol_ppm
                                       ))

        logging.info("剩余任务数: {}".format(len(multiprocess_tasks)))

        # 进行多进程
        with ProcessPoolExecutor(max_workers=25) as executor:
            futures = [executor.submit(multiprocess_row, *task)
                       for task in multiprocess_tasks]

            # 循环future 获得每个运算得到的结果
            for future in as_completed(futures):
                row = future.result()

                filename = row['File_Name']

                # 获得存储的文件名
                # spec_filename, ms2id = spec_util.pFind_Filtered_FileName_to_scanid_filename(
                #     filename)

                # spec_id = row['Scan_No']
                #
                # if not spec_info[0] is None:
                #     spec_cache.add_spec(spec_filename, spec_info, spec_id)

                # NOTE:在future的循环中
                processed_rows.append(row)
                check_point_count += 1

                # 当循环到一定次数，写入数据
                if check_point_count % check_point_save_every == 0:
                    progress.update(rich_task_progress,
                                    advance=check_point_save_every)
                    with open(check_point_file, 'wb') as f:
                        pickle.dump(processed_rows, f)

        # 保存生成的假谱图文件
        # spec_cache.save_result()

        # 最后一次，更新剩余的
        progress.update(rich_task_progress,
                        advance=check_point_count % check_point_save_every)

    results_df = pd.DataFrame(processed_rows)

    return results_df


def main():
    # 设置程序参数， --configpath 来设置配置文件路径
    parser = argparse.ArgumentParser(description='处理重标肽段')
    parser.add_argument(
        '--configpath', help='config.ini 文件路径', default="./config.ini")
    args = parser.parse_args()

    # 解析配置文件
    config = configparser.ConfigParser()
    config.read(args.configpath)

    # 注册日志
    logging.basicConfig(level=logging.INFO, handlers=[RichHandler()])

    # 修饰路径，解析修饰文件
    modification_path = config['config']['modification_path']
    modificationParser = modify_util.ModificationParser(modification_path)

    # NOTE:已经修改为多文件读取
    # 解析出有多少个文件，并获取所有的spec文件路径
    spec_num = config.getint('raw', 'file_num', fallback=1)
    all_spec_path = []
    for i in range(spec_num):
        config_name = f"file_{i + 1}"
        all_spec_path.append(config['raw'][config_name])

    # spec_cache 读取
    spec_cache = spec_cache_util.SpectrumCache(all_spec_path)

    # 希望处理的文件路径
    pfind_filered_path = config['config']['pfind_filered_path']
    # 丰度的门槛 abundance_threshold
    abundance_threshold = config.getfloat(
        'config', 'abundance_threshold', fallback=0.01)

    # 持久化数据，保存中间结果
    check_point_file = config['config']['check_point_file']

    # 寻找重标肽段时允许质量相差多少
    mass_rol = config.getfloat('config', 'mass_rol', fallback=20)
    # 寻找重标肽段时允许保留时间相差多少
    retent_time_rol = config.getfloat(
        'config', 'retent_time_rol', fallback=0.2)
    # 谱图匹配的tol_ppm
    tol_ppm = config.getfloat('config', 'tol_ppm', fallback=20)

    # 进行处理肽段
    results_df = handle_peptide(pfind_filered_path, abundance_threshold,
                                modificationParser,
                                spec_cache, check_point_file,
                                retent_time_rol, mass_rol,
                                tol_ppm
                                )

    outfile = config['config']['outfile']
    # 将结果写入文件
    results_df.to_csv(outfile, sep=',', index=False)
    print(f"结果已保存到 {outfile}")


if __name__ == "__main__":
    main()
