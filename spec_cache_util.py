from pyteomics import mgf
import logging
import re
import os
import pickle
import hashlib


_TITLE_PAT = re.compile(r'^(.+?)\.(\d+)\.(\d+)\.(\d+)')


def get_file_hash(filepath):
    """获取文件内容的哈希值用于缓存命名"""
    file_stat = os.stat(filepath)
    file_info = f"{filepath}-{file_stat.st_mtime_ns}"
    hasher = hashlib.md5(file_info.encode('utf-8'))
    return hasher.hexdigest()


def _extract_scan_from_title(title):
    """从 pFind 转的 MGF TITLE 提取 scan id (整数).

    支持两种 TITLE 写法:
    - pFind 简洁版: 'LUMOS2_..._1.47595.47595.2.0.dta'
    - msconvert 默认: 'LUMOS2_..._F1_R1.3.3.2 File:"...", NativeID:"..."'

    取第 2 段 (group(2)) 即 scan_first. 与 PSM 行 File_Name 同源.
    """
    m = _TITLE_PAT.match(title)
    if not m:
        raise ValueError(f"无法从 TITLE 提取 scan id: {title!r}")
    return int(m.group(2))


class SpectrumCache:
    """缓存所有 MGF 中的 MS2 谱图.

    内部存储:
        ms2scanid_to_spec[file_stem][scan_id] = spec_dict
    spec_dict 是扁平结构 (见 design doc §1):
        {
            'scan_id': int,
            'title': str,
            'mz_array': ndarray[float],
            'intensity_array': ndarray[float],
            'rt_min': float,
            'pepmass': float,
            'charge': int,
        }
    """

    def __init__(self, all_spec_file):
        self.all_spec_file = all_spec_file
        self.ms2scanid_to_spec = {}
        self.light_ms2id = {}

        for mgf_file in all_spec_file:
            file_stem = self._get_filename_stem(mgf_file)
            self.ms2scanid_to_spec[file_stem] = self._load_all_mgf(mgf_file)
            self.light_ms2id[file_stem] = set()

    def _get_filename_stem(self, filepath):
        filename = os.path.basename(filepath)
        stem, _ = os.path.splitext(filename)
        return stem

    def _load_all_mgf(self, mgf_file):
        logging.info("加载谱图文件 {}".format(mgf_file))

        cache_file = f"../{get_file_hash(mgf_file)}_mgf.cache"

        if os.path.exists(cache_file):
            logging.info("存在cache, 加载cache {}".format(mgf_file))
            with open(cache_file, 'rb') as f:
                return pickle.load(f)

        scanid_to_spec = {}

        with mgf.read(mgf_file) as reader:
            for spectrum in reader:
                params = spectrum['params']
                title = params['title']

                try:
                    scan_id = _extract_scan_from_title(title)
                except ValueError as e:
                    logging.warning("跳过无法解析的 TITLE: {}".format(e))
                    continue

                pepmass_field = params.get('pepmass')
                if pepmass_field is None:
                    logging.warning(
                        "跳过缺 PEPMASS 的谱图 scan={}".format(scan_id))
                    continue
                pepmass = float(pepmass_field[0])

                charge_field = params.get('charge')
                if charge_field is None or len(charge_field) == 0:
                    charge_val = 1
                else:
                    charge_val = int(charge_field[0])

                rt_sec = params.get('rtinseconds')
                if rt_sec is None:
                    logging.warning(
                        "谱图 scan={} 缺 RTINSECONDS, rt_min 置 None".format(
                            scan_id))
                    rt_min = None
                else:
                    rt_min = float(rt_sec) / 60.0

                scanid_to_spec[scan_id] = {
                    'scan_id': scan_id,
                    'title': title,
                    'mz_array': spectrum['m/z array'],
                    'intensity_array': spectrum['intensity array'],
                    'rt_min': rt_min,
                    'pepmass': pepmass,
                    'charge': charge_val,
                }

        with open(cache_file, 'wb') as f:
            pickle.dump(scanid_to_spec, f)

        return scanid_to_spec

    def get_ms2_spec(self, scan_id, file_name):
        return self.ms2scanid_to_spec.get(file_name, {}).get(int(scan_id))

    def add_light_ms2_spec(self, scan_id, file_name):
        if file_name not in self.light_ms2id:
            return
        self.light_ms2id[file_name].add(int(scan_id))

    def get_spectra_near_scan_id(self, scan_id, file_name,
                                 min_mass_offset, max_mass_offset, window=0.4):
        """返回扫描号 scan_id 时间前后 window 分钟内、母离子 neutral mass
        落入指定窗口的所有谱图.

        参数:
            min_mass_offset: 相对 target neutral mass 的最小偏移 (Da).
                             实际下限 = target_mass + min_mass_offset
            max_mass_offset: 相对 target neutral mass 的最大偏移 (Da).
                             实际上限 = target_mass + max_mass_offset
            window:          保留时间窗口 (分钟, ±)

        候选 charge 强制等于 target_charge (函数内强制), 所以
        neutral mass = pepmass × charge 用同一个 charge 转换.

        典型调用 (覆盖 fullP / zeroP 并集, Da 空间):
            zero_p_shift_Da = n_K*6.020132 + n_R*10.008275
            full_p_shift_Da = zero_p_shift_Da + n_P*6.013813
            min_mass_offset = max(0, zero_p_shift_Da - 10)
            max_mass_offset = full_p_shift_Da + 10
        """
        target_spec = self.get_ms2_spec(scan_id, file_name)
        if target_spec is None:
            raise ValueError(f"找不到扫描号 {scan_id}")

        target_time = target_spec['rt_min']
        target_mz = target_spec['pepmass']
        target_charge = target_spec['charge']

        target_mass = target_mz * target_charge
        min_mass = target_mass + min_mass_offset
        max_mass = target_mass + max_mass_offset

        if target_time is None:
            raise ValueError(f"扫描号 {scan_id} 无扫描时间信息")

        result = []

        # 向前查找
        for sid in range(scan_id - 1, 0, -1):
            tot_spec = self.get_ms2_spec(sid, file_name)
            if tot_spec is None:
                continue
            if int(sid) in self.light_ms2id[file_name]:
                continue
            if tot_spec['charge'] != target_charge:
                continue
            if tot_spec['rt_min'] is None:
                continue
            dt = abs(tot_spec['rt_min'] - target_time)
            if dt <= window:
                cand_mass = tot_spec['pepmass'] * tot_spec['charge']
                if min_mass <= cand_mass <= max_mass:
                    result.append(tot_spec)
            else:
                break

        # 向后查找
        for sid in range(scan_id + 1, scan_id + 1000):
            tot_spec = self.get_ms2_spec(sid, file_name)
            if tot_spec is None:
                continue
            if int(sid) in self.light_ms2id[file_name]:
                continue
            if tot_spec['charge'] != target_charge:
                continue
            if tot_spec['rt_min'] is None:
                continue
            dt = abs(tot_spec['rt_min'] - target_time)
            if dt <= window:
                cand_mass = tot_spec['pepmass'] * tot_spec['charge']
                if min_mass <= cand_mass <= max_mass:
                    result.append(tot_spec)
            else:
                break

        return target_spec, result
