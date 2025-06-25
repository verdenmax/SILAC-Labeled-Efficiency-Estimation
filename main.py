import argparse
import configparser
import pandas as pd

import logging
from rich.logging import RichHandler

import spec_util
import modify_util
import spec_cache_util
import spec_match_util

# 主要思路
# 先过滤出所有的轻标肽段
# 对于每个肽段，生成其母离子同位素峰簇
# 然后枚举C原子重标的比例，生成多组同位素峰簇
# 然后在MS1比较，那个峰簇匹配更好
# 这样就生成了所有的轻标和对应的重标信息了


def handle_peptide(pfind_filered_path, abundance_threshold,
                   heavy_step, modificationParser, spec_cache):
    logging.info("处理 {} 文件".format(pfind_filered_path))
    # 读取文件
    df = pd.read_csv(pfind_filered_path, sep='\t')

    # 筛选出轻标的行
    df = spec_util.filter_label_light(df)

    results = []

    # 遍历每一行数据，提取序列、母离子质量和修饰，进行计算
    for _, row in df.iterrows():
        filename = row['File_Name']
        sequence = row['Sequence']
        charge = row['Charge']
        modification = row['Modification']

        logging.info("handle seq: {} charge: {} modify: {}".format(
            sequence, charge, modification))

        # NOTE: 现在不需要过滤了

        spec_filename, ms2id = spec_util.pFind_Filtered_FileName_to_scanid_filename(
            filename)

        # 获得这个对应的ms1谱图
        ms1_id, spec = spec_cache.get_ms1spectrum_by_ms2scan_id(
            ms2id, spec_filename)

        # 进行处理，获得丰度对应的同位素峰簇
        base_isotopic, all_abundance_isotopic = spec_util.calc_peptide_isotopic_mass(
            sequence, modification, charge, abundance_threshold,
            heavy_step, modificationParser)

        # 根据上面获得的spec谱图和 all_abundance_isotopic 进行 谱图match
        mz_array = spec['m/z array']
        intensity_array = spec['intensity array']

        best_abundance = spec_match_util.match_isotopic_pattern(
            mz_array, intensity_array, base_isotopic, all_abundance_isotopic)

        logging.info("C13重标丰度{}".format(best_abundance))

        # 记录最好的丰度
        row["best_abundance"] = best_abundance
        results.append(row)

    results_df = pd.DataFrame(results)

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
    heavy_step = config.getfloat(
        'config', 'heavy_step', fallback=0.005)

    # 进行处理肽段
    results_df = handle_peptide(pfind_filered_path, abundance_threshold,
                                heavy_step, modificationParser, spec_cache)

    outfile = config['config']['outfile']
    # 将结果写入文件
    results_df.to_csv(outfile, sep=',', index=False)
    print(f"结果已保存到 {outfile}")


if __name__ == "__main__":
    main()
