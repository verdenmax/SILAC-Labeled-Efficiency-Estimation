from pyteomics import mzml
import logging
import re
import os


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

        # NOTE: 已经修改成多文件
        # NOTE: 经过测试，多线程没用

        for mzml_file in all_spec_file:
            file_stem = self._get_filename_stem(mzml_file)
            self.ms1scanid_to_spec[file_stem], self.ms2id_to_ms1id[file_stem] = self._load_all_spectra(mzml_file
                                                                                                       )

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

        totms1scanid_to_spec = {}
        totms2id_to_ms1id = {}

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

                    # 对应的ref 的ms1的 scanid
                    ms1_id = self._extract_scan_number(
                        precursor.get('spectrumRef', None))

                    # 组件映射关系
                    totms2id_to_ms1id[scan_id] = ms1_id

        return totms1scanid_to_spec, totms2id_to_ms1id

    def get_ms1spectrum_by_ms2scan_id(self, scan_id, file_name):
        # 先获得ms1_id，然后获得spec
        # NOTE: 注意，从{}中查询时，id需要是int
        ms1_id = self.ms2id_to_ms1id.get(file_name, {}).get(int(scan_id), 1)
        return ms1_id, self.ms1scanid_to_spec.get(file_name, {}).get(int(ms1_id))
