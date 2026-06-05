"""PFB (pXtract3) 二进制读取: 跳读单张谱.

布局见 docs/PFB.md §1/§3:
  Header 24B: 3×int(empty) + addr_list_addr(q) + Scan_Num(i)
  Body ×N:    prop_len(i) + prop(utf-8) + peak_num(i) + mz(N d) + intensity(N d)
  Footer:     addr_list[N](q) @ addr_list_addr  每张谱起始偏移
"""
import os
import struct
from dataclasses import dataclass
from typing import Optional

import numpy as np


@dataclass
class Spectrum:
    scan_no: int
    ms_level: int
    rt: float
    mz_array: np.ndarray
    intensity_array: np.ndarray
    precursor_scan: Optional[int]    # MS2 only
    monoisotopic_mz: Optional[float]  # MS2 only
    charge: Optional[int]             # MS2 only


class PfbReader:
    """启动读 footer 建立 {scan -> addr} 映射, 之后 seek 跳读单张谱."""

    def __init__(self, path: str, intensity_dtype: str = 'd'):
        self.path = path
        self.intensity_dtype = intensity_dtype  # 'd'=double(默认) / 'f'=float
        self._inten_size = struct.calcsize(intensity_dtype)
        self._f = open(path, 'rb')
        try:
            self._scan_to_addr = self._load_index()
        except Exception:
            self._f.close()  # 构造失败不泄漏句柄
            raise

    def _load_index(self):
        f = self._f
        f.seek(0)
        f.read(12)  # 3 empty int
        addr_list_addr = struct.unpack('q', f.read(8))[0]
        total = struct.unpack('i', f.read(4))[0]
        f.seek(addr_list_addr, os.SEEK_SET)
        addr_list = struct.unpack(f'{total}q', f.read(total * 8))
        # 启动期校验 intensity 字宽: 对**首个非空谱** (pnum>0) 按当前 dtype 解析出的
        # 结束偏移须等于下一张谱起始 (或 footer 起始). 不符说明 intensity_dtype
        # 选错 (double vs float), 立即报错而非静默读垃圾 (spec §4.1/§8.1).
        # 跳过 pnum==0 的谱 (其字节数与 dtype 无关, 无法借此判别).
        self._validate_intensity_dtype(addr_list, addr_list_addr)
        # 默认按 scan == index+1; 但用每张谱 property 的 Scan 字段建真实映射,
        # 不依赖连续假设 (spec 安全补丁).
        mapping = {}
        for addr in addr_list:
            scan = self._peek_scan(addr)
            mapping[scan] = addr
        return mapping

    def _validate_intensity_dtype(self, addr_list, addr_list_addr):
        total = len(addr_list)
        for i, addr in enumerate(addr_list):
            plen, pnum = self._peek_plen_pnum(addr)
            if pnum == 0:
                continue  # 空谱无法判别字宽
            expected_end = addr_list[i + 1] if i + 1 < total else addr_list_addr
            computed_end = (addr + 4 + plen + 4
                            + pnum * 8 + pnum * self._inten_size)
            if computed_end != expected_end:
                raise ValueError(
                    f"PFB intensity 字宽校验失败 (intensity_dtype={self.intensity_dtype!r}): "
                    f"谱(addr={addr})解析结束偏移 {computed_end} != 预期 {expected_end}. "
                    f"请检查 config.ini 的 [pfb] intensity_dtype (d=double / f=float).")
            return  # 首个非空谱通过即可

    def _peek_plen_pnum(self, addr):
        f = self._f
        f.seek(addr, os.SEEK_SET)
        plen = struct.unpack('i', f.read(4))[0]
        f.seek(plen, os.SEEK_CUR)
        pnum = struct.unpack('i', f.read(4))[0]
        return plen, pnum

    def _peek_scan(self, addr):
        f = self._f
        f.seek(addr, os.SEEK_SET)
        plen = struct.unpack('i', f.read(4))[0]
        prop = f.read(plen).decode('utf-8').rstrip('\x00')
        return int(prop.split('\t')[0])

    def get_spectrum(self, scan_no: int) -> Spectrum:
        scan_no = int(scan_no)
        if scan_no not in self._scan_to_addr:
            raise KeyError(f"PFB 中找不到 scan {scan_no}")
        f = self._f
        f.seek(self._scan_to_addr[scan_no], os.SEEK_SET)
        plen = struct.unpack('i', f.read(4))[0]
        tokens = f.read(plen).decode('utf-8').rstrip('\x00').split('\t')

        scan = int(tokens[0])
        ms_level = int(tokens[1])
        rt = float(tokens[2])

        charge = precursor_scan = mono_mz = None
        if ms_level == 2:
            charge = int(tokens[4])
            precursor_scan = int(tokens[9])
            mono_mz = float(tokens[12])

        pnum = struct.unpack('i', f.read(4))[0]
        if pnum > 0:
            mz = np.array(struct.unpack(f'{pnum}d', f.read(pnum * 8)),
                          dtype=np.float64)
            raw_inten = f.read(pnum * self._inten_size)
            inten = np.array(
                struct.unpack(f'{pnum}{self.intensity_dtype}', raw_inten),
                dtype=np.float64)
        else:
            mz = np.array([], dtype=np.float64)
            inten = np.array([], dtype=np.float64)

        return Spectrum(scan_no=scan, ms_level=ms_level, rt=rt,
                        mz_array=mz, intensity_array=inten,
                        precursor_scan=precursor_scan,
                        monoisotopic_mz=mono_mz, charge=charge)

    def close(self):
        if self._f and not self._f.closed:
            self._f.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()
