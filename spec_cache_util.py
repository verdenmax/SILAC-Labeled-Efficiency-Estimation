from pyteomics import mzml
from pyteomics import mgf
import logging
import re
import os
import pickle
import hashlib


def get_file_hash(filepath):
    """获取文件内容的哈希值用于缓存命名"""

    file_stat = os.stat(filepath)
    file_info = f"{filepath}-{file_stat.st_mtime_ns}"  # 组合文件名和时间戳

    # 生成哈希
    hasher = hashlib.md5(file_info.encode('utf-8'))
    return hasher.hexdigest()

# 将谱图数据缓存到内存中，方便使用
# NOTE: 这里需要提取出两个信息
# 1. ms2谱图号对应的ms1谱图号
# 2. ms1谱图对应的谱图信息
# 由于会有不同文件的信息，所以最外层是一个{file: {}}
# 内层的{} 是一个{id: spec} （对于ms1谱图需要）
# {ms2id : ms1id} （将ms1id转化为ms2id）


class SpectrumCache:
    def __init__(self, all_spec_file):
        self.all_spec_file = all_spec_file
        self.ms1scanid_to_spec = {}
        self.ms2id_to_ms1id = {}
        self.ms2scanid_to_spec = {}

        self.light_ms2id = {}

        self.ms2_result = {}

        # NOTE: 已经修改成多文件
        # NOTE: 经过测试，多线程没用

        for mzml_file in all_spec_file:
            file_stem = self._get_filename_stem(mzml_file)

            # 接受解析的结果
            (
                self.ms1scanid_to_spec[file_stem],
                self.ms2id_to_ms1id[file_stem],
                self.ms2scanid_to_spec[file_stem]
            ) = self._load_all_spectra(mzml_file)

            self.light_ms2id[file_stem] = set()

    def _get_filename_stem(self, filepath):
        filename = os.path.basename(filepath)
        stem, _ = os.path.splitext(filename)
        return stem

    def _extract_scan_number(self, scan_id_str):
        """
        从谱图 ID 字符串中提取 scan number（整数）。
        例如："controllerType=0 controllerNumber=1 scan=1234" -> 1234
        """
        match = re.search(r'scan=(\d+)', scan_id_str)
        if match:
            return int(match.group(1))
        else:
            raise ValueError(f"无法从 scan_id 提取扫描号: {scan_id_str}")

    def _load_all_spectra(self, mzml_file):
        logging.info("加载谱图文件 {}".format(mzml_file))

        cache_file = f"../{get_file_hash(mzml_file)}.cache"

        if os.path.exists(cache_file):
            logging.info("存在cache，加载cahe {}".format(mzml_file))
            with open(cache_file, 'rb') as f:
                return pickle.load(f)

        totms1scanid_to_spec = {}
        totms2id_to_ms1id = {}
        totms2scanid_to_spec = {}

        # 打开当前文件
        with mzml.PreIndexedMzML(mzml_file) as reader:
            # 遍历所有的spec
            for spec in reader:

                if spec['ms level'] == 1:
                    # 解析内容，记录 totms1scanid_to_spec
                    scan_id = self._extract_scan_number(spec['id'])

                    # 记录当前id对应的谱图
                    totms1scanid_to_spec[scan_id] = spec
                else:
                    # 当前ms2 的scanid
                    scan_id = self._extract_scan_number(spec['id'])
                    precursor = spec['precursorList']['precursor'][0]

                    # 记录当前id对应谱图
                    totms2scanid_to_spec[scan_id] = spec

                    # 对应的ref 的ms1的 scanid
                    ms1_id = self._extract_scan_number(
                        precursor.get('spectrumRef', None))

                    # 组件映射关系
                    totms2id_to_ms1id[scan_id] = ms1_id

        # 保存缓存
        with open(cache_file, 'wb') as f:
            pickle.dump((totms1scanid_to_spec, totms2id_to_ms1id,
                        totms2scanid_to_spec), f)

        return totms1scanid_to_spec, totms2id_to_ms1id, totms2scanid_to_spec

    def get_ms2_spec(self, scan_id, file_name):
        # 根据扫描号，获得谱图信息
        return self.ms2scanid_to_spec.get(file_name, {}).get(int(scan_id))

    def add_light_ms2_spec(self, scan_id, file_name):
        # 若 spec_cache 没加载该文件（本地子集运行场景），直接忽略
        if file_name not in self.light_ms2id:
            return
        self.light_ms2id[file_name].add(int(scan_id))

    def get_ms1spectrum_by_ms2scan_id(self, scan_id, file_name):
        # 先获得ms1_id，然后获得spec
        # NOTE: 注意，从{}中查询时，id需要是int
        ms1_id = self.ms2id_to_ms1id.get(file_name, {}).get(int(scan_id))
        if ms1_id is None:
            return None, None
        return ms1_id, self.ms1scanid_to_spec.get(file_name, {}).get(
            int(ms1_id))

    # 重标 ms2 距轻标 ms2 在保留时间维度的最小间隔 (单位: min).
    # pyteomics 的 'scan start time' 默认是分钟, 0.5 min = 30 s.
    # 太近的两张 ms2 谱基本属同一个 LC 峰内被重复隔离, 一般不会是真重标
    # (轻/重标在 LC 上有 SILAC 同位素效应造成的轻微 RT 漂移, 但仍属不同峰).
    MIN_RT_GAP_MIN = 0.5

    def get_spectra_near_scan_id(self, scan_id, file_name, c_increase, mz_rol=20, window=0.2):
        """
        返回扫描号 scan_id 时间前后 window 分钟内的所有谱图列表

        参数:
            c_increase: 重标 m/z 上限相对轻标的最大正向偏移 (Da, 直接当 Da 用)
            mz_rol:     (deprecated, 不再使用) 早期作为 ppm 容差, 现窗口固定到 Da
            window:     保留时间窗口 (min)

        重标母离子 m/z 窗口: [target_mz, target_mz + c_increase].
        重标永远比轻标重 (K/R/P 同位素增重), 因此下限就是轻标 m/z 本身.
        RT 窗口: MIN_RT_GAP_MIN <= |Δt| <= window (剔除 30 s 内的近邻 ms2).
        如果 window <= MIN_RT_GAP_MIN, 候选会恒为空, 调用方需保证 window 够大.
        """
        # 先获取目标谱图
        target_spec = self.get_ms2_spec(scan_id, file_name)
        if target_spec is None:
            raise ValueError(f"找不到扫描号 {scan_id}")

        target_time = target_spec['scanList']['scan'][0].get('scan start time')
        target_mz = (target_spec['precursorList']['precursor'][0]
                     ['selectedIonList']['selectedIon'][0].get(
                         'selected ion m/z')
                     )

        target_charge = (target_spec['precursorList']['precursor'][0]
                         ['selectedIonList']['selectedIon'][0].get(
                         'charge state')
                         )

        # 重标 m/z 窗口: [轻标 m/z, 轻标 m/z + c_increase]
        # 不再使用 ppm 容差, 因为下限被钉在 target_mz, 上限直接给 Da 余量
        min_mz = target_mz
        max_mz = target_mz + c_increase

        if target_time is None:
            raise ValueError(f"扫描号 {scan_id} 无扫描时间信息")

        min_rt_gap = self.MIN_RT_GAP_MIN

        # 找出所有时间在 target_time ± window 的谱图
        result = []

        # 向前查找
        for sid in range(scan_id - 1, 0, -1):
            tot_spec = self.get_ms2_spec(sid, file_name)

            if tot_spec is None:
                continue

            # 跳过轻标
            if int(sid) in self.light_ms2id[file_name]:
                continue

            tot_time = tot_spec['scanList']['scan'][0].get('scan start time')

            tot_mz = (tot_spec['precursorList']['precursor'][0]
                      ['selectedIonList']['selectedIon'][0].get(
                'selected ion m/z')
            )

            tot_charge = (tot_spec['precursorList']['precursor'][0]
                          ['selectedIonList']['selectedIon'][0].get(
                'charge state'))

            if tot_charge != target_charge:
                continue

            dt = abs(tot_time - target_time)
            if dt <= window:
                # RT 距轻标 < 30 s 的候选剔除 (同一 LC 峰内的重复隔离)
                if dt < min_rt_gap:
                    continue
                if tot_mz >= min_mz and tot_mz <= max_mz:
                    result.append(tot_spec)
            else:
                break

        # 向后查找
        for sid in range(scan_id + 1, scan_id+1000):

            tot_spec = self.get_ms2_spec(sid, file_name)

            if tot_spec is None:
                continue

            # 跳过轻标
            if int(sid) in self.light_ms2id[file_name]:
                continue

            tot_time = tot_spec['scanList']['scan'][0].get('scan start time')

            tot_mz = (tot_spec['precursorList']['precursor'][0]
                      ['selectedIonList']['selectedIon'][0].get(
                'selected ion m/z')
            )

            tot_charge = (tot_spec['precursorList']['precursor'][0]
                          ['selectedIonList']['selectedIon'][0].get(
                'charge state'))

            if tot_charge != target_charge:
                continue

            dt = abs(tot_time - target_time)
            if dt <= window:
                if dt < min_rt_gap:
                    continue
                if tot_mz >= min_mz and tot_mz <= max_mz:
                    result.append(tot_spec)
            else:
                break

        return target_spec, result

    # 保存二级谱假谱
    def add_spec(self, spec_filename, spec_info, scan_id):
        (spec_id, spec_mz, spec_inten) = spec_info

        # scan_id = self._extract_scan_number(spec_id)

        spectrum = self.ms2_result.get(spec_filename, {}).get(scan_id)

        if spectrum is None:
            if spec_filename not in self.ms2_result:
                self.ms2_result[spec_filename] = {}

            totspec = self.get_ms2_spec(
                scan_id, spec_filename)

            totspec['m/z array'] = spec_mz
            totspec['intensity array'] = spec_inten

            self.ms2_result[spec_filename][scan_id] = totspec
        else:
            spectrum['m/z array'].extend(spec_mz)
            spectrum['intensity array'].extend(spec_inten)

            self.ms2_result[spec_filename][scan_id] = spectrum

        # logging.info(self.ms2_result)

    # 保存结果
    def save_result(self):
        for mzml_file in self.all_spec_file:
            file_stem = self._get_filename_stem(mzml_file)

            self._save_spec(file_stem, mzml_file)

    def _save_spec(self, file_stem, input_file):
        output_file = f"{file_stem}_fake.mgf"

        input_file = re.sub(r'\.mzML$', '.mgf', input_file)

        # 1. 读取 MGF 文件
        spectra = []
        with mgf.read(input_file) as reader:
            for spectrum in reader:
                # 2. 对每个 MS2 谱图进行修改（示例操作）

                params = spectrum['params']

                title = params['title']

                scanid = self._extract_scan_number(title)

                if scanid in self.ms2_result.get(file_stem):
                    # 替换原始数据
                    mz_array = self.ms2_result[file_stem][scanid]['m/z array']
                    intensity_array = self.ms2_result[file_stem][scanid]['intensity array']

                    # 设定m/z容忍度 (根据仪器精度调整，通常FTMS用0.01，ITMS用0.1)
                    TOLERANCE = 0.000001  # 单位：m/z

                    # 创建字典合并相同m/z的峰 (保留最高强度)
                    peak_dict = {}
                    for mz, intensity in zip(mz_array, intensity_array):
                        # 查找是否已有接近的m/z值
                        found = False
                        for existing_mz in list(peak_dict.keys()):
                            if abs(mz - existing_mz) <= TOLERANCE:
                                # 保留强度更高的峰
                                if intensity > peak_dict[existing_mz]:
                                    peak_dict[existing_mz] = intensity
                                found = True
                                break

                        # 如果是新峰则添加
                        if not found:
                            peak_dict[mz] = intensity

                    # 提取合并后的数据
                    merged_mz = list(peak_dict.keys())
                    merged_intensity = list(peak_dict.values())

                    sorted_indices = sorted(
                        range(len(merged_mz)), key=lambda i: merged_mz[i])

                    spectrum['m/z array'] = [merged_mz[i]
                                             for i in sorted_indices]
                    spectrum['intensity array'] = [merged_intensity[i]
                                                   for i in sorted_indices]

                    spectra.append(spectrum)
                    # logging.info("modify")
                    # logging.info(spectrum['intensity array'])

                    # 将修改后的谱图加入列表
                elif scanid in self.ms1scanid_to_spec.get(file_stem):
                    spectra.append(spectrum)

        # 3. 写回新 MGF 文件
        mgf.write(output=output_file, spectra=spectra)

        logging.info("生成谱图: {}".format(output_file))
