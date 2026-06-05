# P 重标效率拟合工具 Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 新建独立下游工具 `p_label_efficiency/`, 读上游 `SILAC_mix.csv` + PFB 谱图, 对每条 PSM 拟合脯氨酸 P 的 ¹³C 重标个数 k, 输出 `p_efficiency = k_best / n_P`.

**Architecture:** 纯函数式分层: `pfb_reader` 跳读 PFB 单张谱; `envelope` 在容差内取峰; `shift_calc` 算 SILAC 质量平移; `fit` 组装单条 PSM 的 cosine 曲线并选 k; `main` 做 CSV ↔ fit 的 I/O 胶水. 只读上游产物, 不改上游代码.

**Tech Stack:** Python 3 (stdlib `struct`/`configparser`/`argparse`), numpy, pandas, pytest, rich (进度条, 复用项目已有依赖).

**设计依据:** `docs/superpowers/specs/2026-06-05-p-labeling-efficiency-design.md`
**PFB 格式依据:** `docs/PFB.md` §1 (布局) / §3 (权威读范例)

---

## 关键常数 (全工具统一, 来自 spec §3.0)

```python
DM_K = 6.020132        # K 全重标 (¹³C6)
DM_R = 10.008275       # R 全重标 (¹³C6 + ¹⁵N4)
DM_P_PER = 6.013813    # 每个 P 全重标 (¹³C5 + ¹⁵N1)
NEUTRON = 1.0033548    # 同位素峰间距
PROTON = 1.00727646688 # 质子质量
```

## PFB 二进制布局 (来自 docs/PFB.md)

```
Header (24 B):  3×int(empty, 12B) + addr_list_addr(long long 'q', 8B) + Scan_Num(int 'i', 4B)
Loop body ×N:   property_str_len(i) + property_str(utf-8) + Peak_Num(i)
                + mz[Peak_Num](double 'd') + intensity[Peak_Num](double 'd')
Footer:         seek(addr_list_addr); addr_list[N](long long 'q')  每张谱起始字节偏移
```

property_str 以 `\t` 分隔, token 索引:
- 公共: `[0]Scan(int) [1]MsType(int 1=MS1/2=MS2) [2]RT(float) [3]InstrumentType(str)`
- MS2 追加: `[4]Charge(int) [5]MH+ [6]IonInjTime [7]ActCenter [8]ActType [9]PrecursorScan(int) [10]ActWindow [11]NCE [12]monoisotopicMz`

> **字宽注意:** `docs/PFB.md` 写范例把 intensity 写成 `float`, 但读范例 (含权威 §3) 读成 `double`. 本工具默认按 `double` (与权威读范例一致), 并参数化 `intensity_dtype`; Task 8 用真实文件校验.

## File Structure

| 文件 | 职责 |
|---|---|
| `p_label_efficiency/__init__.py` | 空包标识 |
| `p_label_efficiency/shift_calc.py` | SILAC 常数 + `delta_m_total(n_K,n_R,k)` |
| `p_label_efficiency/envelope.py` | `extract_envelope(mz,inten,centers,tol_ppm)` 容差内取最近峰 |
| `p_label_efficiency/pfb_reader.py` | `Spectrum` dataclass + `PfbReader.get_spectrum(scan)` |
| `p_label_efficiency/fit.py` | `fit_psm(row, reader)` → `FitResult` |
| `p_label_efficiency/main.py` | CLI: 读 csv → 每行 fit → 写 csv |
| `p_label_efficiency/config.ini` | 路径/容差/输出 |
| `p_label_efficiency/tests/pfb_builder.py` | 单测用: 构造最小合法 .pfb |
| `p_label_efficiency/tests/test_shift_calc.py` | shift_calc 单测 |
| `p_label_efficiency/tests/test_envelope.py` | envelope 单测 |
| `p_label_efficiency/tests/test_pfb_reader.py` | pfb_reader 单测 (真实二进制) |
| `p_label_efficiency/tests/test_fit.py` | fit 单测 (stub reader) |

**所有命令从 `ms1_calc_SILAC/` 根目录运行.** 测试运行: `python3 -m pytest p_label_efficiency/tests/ -v`

---

## Task 1: 包骨架 + shift_calc (纯函数, 最易先做)

**Files:**
- Create: `p_label_efficiency/__init__.py`
- Create: `p_label_efficiency/tests/__init__.py`
- Create: `p_label_efficiency/shift_calc.py`
- Test: `p_label_efficiency/tests/test_shift_calc.py`

- [ ] **Step 1: 建空包文件**

```bash
mkdir -p p_label_efficiency/tests
: > p_label_efficiency/__init__.py
: > p_label_efficiency/tests/__init__.py
```

- [ ] **Step 2: 写失败测试**

Create `p_label_efficiency/tests/test_shift_calc.py`:

```python
import math
from p_label_efficiency import shift_calc as sc


def test_constants_match_spec():
    assert sc.DM_K == 6.020132
    assert sc.DM_R == 10.008275
    assert sc.DM_P_PER == 6.013813
    assert sc.NEUTRON == 1.0033548
    assert sc.PROTON == 1.00727646688


def test_delta_m_total_k0_only_kr():
    # n_K=1, n_R=0, k=0 → 只 K 偏移
    assert math.isclose(sc.delta_m_total(1, 0, 0), 6.020132, abs_tol=1e-9)


def test_delta_m_total_with_k():
    # n_K=1, n_R=1, k=2 → 6.020132 + 10.008275 + 2*6.013813
    expected = 6.020132 + 10.008275 + 2 * 6.013813
    assert math.isclose(sc.delta_m_total(1, 1, 2), expected, abs_tol=1e-9)


def test_heavy_mono_mz_z2():
    # light_neutral=1000.0, n_K=1,n_R=0,k=2,z=2
    light_neutral = 1000.0
    dm = sc.delta_m_total(1, 0, 2)
    mz = (light_neutral + dm) / 2 + sc.PROTON
    # 验证到小数后 6 位 (spec §八.3)
    assert round(mz, 6) == round((1000.0 + 6.020132 + 2 * 6.013813) / 2
                                 + 1.00727646688, 6)
```

- [ ] **Step 3: 运行验证失败**

Run: `python3 -m pytest p_label_efficiency/tests/test_shift_calc.py -v`
Expected: FAIL — `ModuleNotFoundError` / `AttributeError: module ... has no attribute 'DM_K'`

- [ ] **Step 4: 实现 shift_calc.py**

Create `p_label_efficiency/shift_calc.py`:

```python
"""SILAC 重标质量平移常数与计算 (K6 / R10 / P 每个 ¹³C5¹⁵N1)."""

DM_K = 6.020132         # K 全重标 (¹³C6)
DM_R = 10.008275        # R 全重标 (¹³C6 + ¹⁵N4)
DM_P_PER = 6.013813     # 每个 P 全重标 (¹³C5 + ¹⁵N1)
NEUTRON = 1.0033548     # 同位素峰间距 (¹³C − ¹²C)
PROTON = 1.00727646688  # 质子质量


def delta_m_total(n_K: int, n_R: int, k: int) -> float:
    """K/R 全重标 + k 个 P 重标的总质量平移 (Da)."""
    return n_K * DM_K + n_R * DM_R + k * DM_P_PER
```

- [ ] **Step 5: 运行验证通过**

Run: `python3 -m pytest p_label_efficiency/tests/test_shift_calc.py -v`
Expected: PASS (4 passed)

- [ ] **Step 6: 提交**

```bash
git add p_label_efficiency/__init__.py p_label_efficiency/tests/__init__.py \
        p_label_efficiency/shift_calc.py p_label_efficiency/tests/test_shift_calc.py
git commit -m "FEAT: p_label_efficiency shift_calc — SILAC 质量平移常数与计算

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 2: envelope 提取 (纯 numpy)

**Files:**
- Create: `p_label_efficiency/envelope.py`
- Test: `p_label_efficiency/tests/test_envelope.py`

- [ ] **Step 1: 写失败测试**

Create `p_label_efficiency/tests/test_envelope.py`:

```python
import numpy as np
from p_label_efficiency.envelope import extract_envelope


def _spec():
    # 三根峰: 400.0(强10), 400.5(强20), 401.0(强30)
    mz = np.array([400.0, 400.5, 401.0])
    inten = np.array([10.0, 20.0, 30.0])
    return mz, inten


def test_exact_center_hits_peak():
    mz, inten = _spec()
    out = extract_envelope(mz, inten, [400.0, 400.5, 401.0], tol_ppm=20.0)
    assert list(out) == [10.0, 20.0, 30.0]


def test_no_peak_fills_zero():
    mz, inten = _spec()
    # 405 附近无峰 → 0
    out = extract_envelope(mz, inten, [405.0], tol_ppm=20.0)
    assert out[0] == 0.0


def test_picks_nearest_not_strongest_within_tol():
    # 两根都落入容差时取最近理论 m/z 的那根
    # center=400.000; 400.001(强1) 与 400.004(强999) 都在 20ppm(±0.008) 内
    mz = np.array([400.001, 400.004])
    inten = np.array([1.0, 999.0])
    out = extract_envelope(mz, inten, [400.000], tol_ppm=20.0)
    assert out[0] == 1.0  # 取最近 (400.001), 不取最强


def test_ppm_window_excludes_outside():
    mz = np.array([400.02])  # 距 400.0 = 50 ppm, 超 20ppm
    inten = np.array([99.0])
    out = extract_envelope(mz, inten, [400.0], tol_ppm=20.0)
    assert out[0] == 0.0


def test_empty_spectrum():
    out = extract_envelope(np.array([]), np.array([]), [400.0], tol_ppm=20.0)
    assert list(out) == [0.0]
```

- [ ] **Step 2: 运行验证失败**

Run: `python3 -m pytest p_label_efficiency/tests/test_envelope.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'p_label_efficiency.envelope'`

- [ ] **Step 3: 实现 envelope.py**

Create `p_label_efficiency/envelope.py`:

```python
"""在 MS1 谱图中按理论 m/z 取实测峰强度 (容差内取最近峰, 无峰填 0)."""
import numpy as np


def extract_envelope(mz_array, intensity_array, mz_centers, tol_ppm=20.0):
    """对每个理论 m/z, 在 ±tol_ppm 内取**最近**理论值的峰强度.

    Args:
        mz_array: 谱图 m/z (ndarray, 假定升序; 否则内部排序).
        intensity_array: 对应强度.
        mz_centers: 理论 m/z 列表.
        tol_ppm: 容差 (ppm).
    Returns:
        ndarray shape=(len(mz_centers),) float64, 无峰处为 0.
    """
    mz = np.asarray(mz_array, dtype=np.float64)
    inten = np.asarray(intensity_array, dtype=np.float64)
    out = np.zeros(len(mz_centers), dtype=np.float64)

    if mz.size == 0:
        return out

    for idx, center in enumerate(mz_centers):
        tol_da = center * tol_ppm * 1e-6
        lo, hi = center - tol_da, center + tol_da
        in_win = (mz >= lo) & (mz <= hi)
        if not np.any(in_win):
            continue
        cand_mz = mz[in_win]
        cand_inten = inten[in_win]
        # 取最近理论 m/z 的峰
        nearest = np.argmin(np.abs(cand_mz - center))
        out[idx] = cand_inten[nearest]

    return out
```

- [ ] **Step 4: 运行验证通过**

Run: `python3 -m pytest p_label_efficiency/tests/test_envelope.py -v`
Expected: PASS (5 passed)

- [ ] **Step 5: 提交**

```bash
git add p_label_efficiency/envelope.py p_label_efficiency/tests/test_envelope.py
git commit -m "FEAT: p_label_efficiency envelope — 容差内取最近峰提取 M+0..M+5

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 3: PFB 测试构造器 (无真实 .pfb, 先造一个)

**Files:**
- Create: `p_label_efficiency/tests/pfb_builder.py`
- Test: `p_label_efficiency/tests/test_pfb_builder.py`

构造器自身要可信, 故先给它写一个 round-trip 自测 (用最朴素的顺序解析读回, 不依赖待写的 PfbReader).

- [ ] **Step 1: 写构造器**

Create `p_label_efficiency/tests/pfb_builder.py`:

```python
"""单测用: 在内存/临时文件构造最小合法 PFB.

谱图按 scan 升序连续写入 (index == scan-1), 便于验证 addr_list 索引假设.
intensity 默认 double, 与 docs/PFB.md 权威读范例一致.
"""
import struct


def _ms1_property(scan, rt):
    # [0]Scan [1]MsType=1 [2]RT [3]Instrument
    return f"{scan}\t1\t{rt:.4f}\tFTMS"


def _ms2_property(scan, rt, charge, mh, precursor_scan, mono_mz):
    # 公共 4 + MS2 9 个 token; 中间不需精确的占位用 0
    return (f"{scan}\t2\t{rt:.4f}\tFTMS\t{charge}\t{mh:.6f}\t0.0\t0.0\tHCD\t"
            f"{precursor_scan}\t0.0\t0.0\t{mono_mz:.6f}")


def build_pfb(path, spectra):
    """写一个 PFB 文件.

    Args:
        path: 输出路径.
        spectra: list[dict], 每个 dict:
            {'scan':int, 'ms_level':1|2, 'rt':float,
             'mz':[float], 'intensity':[float],
             # MS2 only:
             'charge':int, 'mh':float, 'precursor_scan':int, 'mono_mz':float}
            必须按 scan == 1,2,3,... 连续升序给出.
    """
    blobs = []          # 每张谱的字节
    for sp in spectra:
        if sp['ms_level'] == 1:
            prop = _ms1_property(sp['scan'], sp['rt'])
        else:
            prop = _ms2_property(sp['scan'], sp['rt'], sp['charge'],
                                 sp['mh'], sp['precursor_scan'], sp['mono_mz'])
        prop_b = prop.encode('utf-8')
        pnum = len(sp['mz'])
        body = struct.pack('i', len(prop_b)) + prop_b + struct.pack('i', pnum)
        body += struct.pack(f'{pnum}d', *sp['mz'])
        body += struct.pack(f'{pnum}d', *sp['intensity'])
        blobs.append(body)

    n = len(blobs)
    header_size = 24  # 3*int(12) + q(8) + int(4)
    # 计算每张谱起始偏移
    addr_list = []
    offset = header_size
    for b in blobs:
        addr_list.append(offset)
        offset += len(b)
    addr_list_addr = offset  # footer 紧跟在 body 之后

    with open(path, 'wb') as f:
        f.write(struct.pack('iii', 0, 0, 0))        # 3 empty int
        f.write(struct.pack('q', addr_list_addr))   # addr_list_addr
        f.write(struct.pack('i', n))                # Scan_Num
        for b in blobs:
            f.write(b)
        f.write(struct.pack(f'{n}q', *addr_list))   # footer
    return path
```

- [ ] **Step 2: 写构造器自测**

Create `p_label_efficiency/tests/test_pfb_builder.py`:

```python
import os
import struct
from p_label_efficiency.tests.pfb_builder import build_pfb


def test_build_and_raw_read(tmp_path):
    p = os.path.join(tmp_path, "t.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0,
         'mz': [400.0, 401.0], 'intensity': [5.0, 6.0]},
        {'scan': 2, 'ms_level': 2, 'rt': 10.1,
         'mz': [100.0], 'intensity': [9.0],
         'charge': 2, 'mh': 801.0, 'precursor_scan': 1, 'mono_mz': 400.5},
    ])
    with open(p, 'rb') as f:
        f.read(12)
        addr_list_addr = struct.unpack('q', f.read(8))[0]
        total = struct.unpack('i', f.read(4))[0]
        assert total == 2
        f.seek(addr_list_addr)
        addr_list = struct.unpack(f'{total}q', f.read(total * 8))
        assert len(addr_list) == 2
        # 跳到第 2 张 (scan=2, index=1)
        f.seek(addr_list[1])
        plen = struct.unpack('i', f.read(4))[0]
        prop = f.read(plen).decode('utf-8').split('\t')
        assert prop[0] == '2' and prop[1] == '2'        # scan / ms_level
        assert prop[9] == '1'                            # precursor_scan
        pnum = struct.unpack('i', f.read(4))[0]
        assert pnum == 1
```

- [ ] **Step 3: 运行验证通过**

Run: `python3 -m pytest p_label_efficiency/tests/test_pfb_builder.py -v`
Expected: PASS (1 passed)

- [ ] **Step 4: 提交**

```bash
git add p_label_efficiency/tests/pfb_builder.py p_label_efficiency/tests/test_pfb_builder.py
git commit -m "TEST: p_label_efficiency PFB 构造器 (单测固件)

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 4: PfbReader + Spectrum

**Files:**
- Create: `p_label_efficiency/pfb_reader.py`
- Test: `p_label_efficiency/tests/test_pfb_reader.py`

- [ ] **Step 1: 写失败测试**

Create `p_label_efficiency/tests/test_pfb_reader.py`:

```python
import os
import numpy as np
import pytest
from p_label_efficiency.tests.pfb_builder import build_pfb
from p_label_efficiency.pfb_reader import PfbReader


def _make(tmp_path):
    p = os.path.join(tmp_path, "r.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0,
         'mz': [400.0, 400.5, 401.0], 'intensity': [5.0, 6.0, 7.0]},
        {'scan': 2, 'ms_level': 2, 'rt': 10.1,
         'mz': [100.0, 200.0], 'intensity': [9.0, 8.0],
         'charge': 3, 'mh': 1200.0, 'precursor_scan': 1, 'mono_mz': 400.0},
        {'scan': 3, 'ms_level': 2, 'rt': 10.2,
         'mz': [50.0], 'intensity': [1.0],
         'charge': 2, 'mh': 800.0, 'precursor_scan': 0, 'mono_mz': 400.0},
    ])
    return p


def test_read_ms1_peaks(tmp_path):
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(1)
    assert s.ms_level == 1
    assert np.allclose(s.mz_array, [400.0, 400.5, 401.0])
    assert np.allclose(s.intensity_array, [5.0, 6.0, 7.0])
    assert s.precursor_scan is None


def test_read_ms2_props(tmp_path):
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(2)
    assert s.ms_level == 2
    assert s.charge == 3
    assert s.precursor_scan == 1
    assert abs(s.monoisotopic_mz - 400.0) < 1e-6


def test_precursor_scan_zero_preserved(tmp_path):
    # precursor_scan=0 必须如实返回 0 (上层 fit 负责跳过), 不可吞成 None
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(3)
    assert s.precursor_scan == 0


def test_scan_field_matches_request(tmp_path):
    r = PfbReader(_make(tmp_path))
    assert r.get_spectrum(2).scan_no == 2


def test_missing_scan_raises(tmp_path):
    r = PfbReader(_make(tmp_path))
    with pytest.raises(KeyError):
        r.get_spectrum(99)
```

- [ ] **Step 2: 运行验证失败**

Run: `python3 -m pytest p_label_efficiency/tests/test_pfb_reader.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'p_label_efficiency.pfb_reader'`

- [ ] **Step 3: 实现 pfb_reader.py**

Create `p_label_efficiency/pfb_reader.py`:

```python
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
        self._scan_to_addr = self._load_index()

    def _load_index(self):
        f = self._f
        f.seek(0)
        f.read(12)  # 3 empty int
        addr_list_addr = struct.unpack('q', f.read(8))[0]
        total = struct.unpack('i', f.read(4))[0]
        f.seek(addr_list_addr, os.SEEK_SET)
        addr_list = struct.unpack(f'{total}q', f.read(total * 8))
        # 默认按 scan == index+1; 但用每张谱 property 的 Scan 字段建真实映射,
        # 不依赖连续假设 (spec 安全补丁).
        mapping = {}
        for addr in addr_list:
            scan = self._peek_scan(addr)
            mapping[scan] = addr
        return mapping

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
```

- [ ] **Step 4: 运行验证通过**

Run: `python3 -m pytest p_label_efficiency/tests/test_pfb_reader.py -v`
Expected: PASS (5 passed)

- [ ] **Step 5: 提交**

```bash
git add p_label_efficiency/pfb_reader.py p_label_efficiency/tests/test_pfb_reader.py
git commit -m "FEAT: p_label_efficiency PfbReader — footer 建索引 + 跳读单张谱

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 5: fit_psm (单条 PSM 的 cosine 拟合 + 选 k + 选 fullP/zeroP)

**Files:**
- Create: `p_label_efficiency/fit.py`
- Test: `p_label_efficiency/tests/test_fit.py`

fit 用 stub reader (内存字典) 测, 不依赖真实 PFB. 输入 `psm_row` 用上游字段名.

- [ ] **Step 1: 写失败测试**

Create `p_label_efficiency/tests/test_fit.py`:

```python
import numpy as np
from p_label_efficiency.pfb_reader import Spectrum
from p_label_efficiency.fit import fit_psm
from p_label_efficiency import shift_calc as sc


class StubReader:
    """scan -> Spectrum 内存映射."""
    def __init__(self, specs):
        self._specs = specs

    def get_spectrum(self, scan):
        scan = int(scan)
        if scan not in self._specs:
            raise KeyError(scan)
        return self._specs[scan]


def _ms1(scan, mz, inten):
    return Spectrum(scan, 1, 10.0, np.array(mz, float),
                    np.array(inten, float), None, None, None)


def _ms2(scan, precursor, charge):
    return Spectrum(scan, 2, 10.0, np.array([], float), np.array([], float),
                    precursor, 0.0, charge)


def _row(seq, charge, mh, scan_no, fullp, zerop, mod=''):
    return {
        'Sequence': seq, 'Charge': charge, 'Exp.MH+': mh,
        'Scan_No': scan_no, 'Modification': mod,
        'fullP_heavy_spec_id': fullp, 'zeroP_heavy_spec_id': zerop,
    }


def _light_centers(mh, z):
    ln = mh - sc.PROTON
    mono = ln / z + sc.PROTON
    return [mono + i * sc.NEUTRON / z for i in range(6)]


def test_n_p_zero_skips():
    # 序列无 P; 轻标 envelope 必须有效 (fit 先查轻标再判 n_P)
    seq, z, mh = 'AAGK', 2, 1000.0
    light_mz = _light_centers(mh, z)
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    specs = {10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in)}
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'n_P_zero'
    assert res.p_efficiency is None
    assert res.n_P == 0


def test_light_precursor_zero_skips():
    row = _row('AAPGK', 2, 500.0, 10, 20, None)
    specs = {10: _ms2(10, 0, 2)}  # 轻标 MS2 precursor=0
    res = fit_psm(row, StubReader(specs))
    assert res.skip_reason == 'light_precursor_zero'


def test_light_mono_missing_skips():
    # 只在 M+1..M+5 放峰, M+0 缺失 → v_light[0]=0 但非全 0
    seq, z, mh = 'AAPGK', 2, 1000.0
    centers = _light_centers(mh, z)
    light_mz = centers[1:]                 # 去掉 M+0
    light_in = [50.0, 20.0, 8.0, 3.0, 1.0]
    specs = {10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in)}
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'light_mono_missing'


def test_perfect_full_label_k_best_equals_nP():
    # 构造: 1 个 P, K6 已重标. 轻标 mono m/z 与重标 k=1 位置都放干净 envelope.
    seq = 'AAPGK'  # n_P=1, n_K=1, n_R=0
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]

    # 重标 k=1: light_neutral + DM_K + 1*DM_P_PER
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h1 = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h1 + i * sc.NEUTRON / z for i in range(6)]
    # k=0 位置 (只 K 重标) 给空, 保证 k=1 cosine 更高
    specs = {
        10: _ms2(10, 1, z),                # 轻标 MS2
        1: _ms1(1, light_mz, light_in),    # 轻标 MS1
        20: _ms2(20, 2, z),                # fullP 重标 MS2 → precursor=2
        2: _ms1(2, heavy_mz, light_in),    # 重标 MS1 (同形状 envelope @ k=1)
    }
    row = _row(seq, z, mh, 10, 20, None)
    res = fit_psm(row, StubReader(specs))
    assert res.skip_reason in (None, '')
    assert res.n_P == 1
    assert res.k_best == 1
    assert res.p_efficiency == 1.0
    assert len(res.cosine_curve) == 2          # k=0,1
    assert res.cosine_curve[1] > res.cosine_curve[0]


def test_tie_picks_smaller_k():
    # 两个 k 的 v_heavy 完全相同 (cosine 并列) → 取较小 k
    seq = 'APPGK'  # n_P=2
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    # 重标 MS1 在 k=1 与 k=2 位置放相同 envelope
    dm1 = sc.delta_m_total(1, 0, 1)
    dm2 = sc.delta_m_total(1, 0, 2)
    mono1 = (light_neutral + dm1) / z + sc.PROTON
    mono2 = (light_neutral + dm2) / z + sc.PROTON
    hmz, hin = [], []
    for base in (mono1, mono2):
        for i in range(6):
            hmz.append(base + i * sc.NEUTRON / z)
            hin.append(light_in[i])
    specs = {
        10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in),
        20: _ms2(20, 2, z), 2: _ms1(2, hmz, hin),
    }
    row = _row(seq, z, mh, 10, 20, None)
    res = fit_psm(row, StubReader(specs))
    assert res.k_best == 1  # 并列取小


def test_picks_higher_cosine_source():
    # fullP 源给干净 envelope, zeroP 源给空谱 → 选 fullP
    seq = 'AAPGK'
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h1 = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h1 + i * sc.NEUTRON / z for i in range(6)]
    specs = {
        10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in),
        20: _ms2(20, 2, z), 2: _ms1(2, heavy_mz, light_in),  # fullP MS1 干净
        30: _ms2(30, 3, z), 3: _ms1(3, [9999.0], [1.0]),     # zeroP MS1 空
    }
    row = _row(seq, z, mh, 10, 20, 30)
    res = fit_psm(row, StubReader(specs))
    assert res.heavy_source == 'fullP'
    assert res.heavy_ms1_scan == 2
```

- [ ] **Step 2: 运行验证失败**

Run: `python3 -m pytest p_label_efficiency/tests/test_fit.py -v`
Expected: FAIL — `ModuleNotFoundError: No module named 'p_label_efficiency.fit'`

- [ ] **Step 3: 实现 fit.py**

Create `p_label_efficiency/fit.py`:

```python
"""单条 PSM: 轻标 envelope 模板 → 重标 k 平移 cosine 曲线 → 选 k / 选 fullP|zeroP."""
from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from . import shift_calc as sc
from .envelope import extract_envelope


@dataclass
class FitResult:
    light_ms1_scan: Optional[int] = None
    heavy_ms1_scan: Optional[int] = None
    heavy_source: Optional[str] = None       # 'fullP' / 'zeroP'
    light_envelope: Optional[list] = None
    n_P: int = 0
    cosine_curve: Optional[list] = None
    k_best: Optional[int] = None
    p_efficiency: Optional[float] = None
    skip_reason: Optional[str] = None


def _cosine(a, b):
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na == 0 or nb == 0:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def _safe_int(v):
    try:
        if v is None:
            return None
        s = str(v).strip()
        if s == '' or s.lower() == 'nan':
            return None
        return int(float(s))
    except (TypeError, ValueError):
        return None


def fit_psm(psm_row, reader, n_envelope=6, tol_ppm=20.0):
    """对单条 PSM 拟合 P 重标个数. 返回 FitResult."""
    res = FitResult()
    seq = str(psm_row['Sequence'])
    n_P = seq.count('P')
    n_K = seq.count('K')
    n_R = seq.count('R')
    res.n_P = n_P

    z_light = _safe_int(psm_row.get('Charge')) or 1
    z_light = max(z_light, 1)
    mh = float(psm_row['Exp.MH+'])
    light_neutral = mh - sc.PROTON
    mono_mz_light = light_neutral / z_light + sc.PROTON
    light_centers = [mono_mz_light + i * sc.NEUTRON / z_light
                     for i in range(n_envelope)]

    light_ms2_scan = _safe_int(psm_row.get('Scan_No'))

    # ── 轻标 MS2 → precursor ─────────────────────────────────
    try:
        light_ms2 = reader.get_spectrum(light_ms2_scan)
    except KeyError:
        res.skip_reason = 'light_ms2_not_found'
        return res
    if not light_ms2.precursor_scan:   # 0 or None
        res.skip_reason = 'light_precursor_zero'
        return res
    res.light_ms1_scan = light_ms2.precursor_scan

    # ── 轻标 MS1 → v_light ───────────────────────────────────
    try:
        light_ms1 = reader.get_spectrum(light_ms2.precursor_scan)
    except KeyError:
        res.skip_reason = 'light_ms1_not_found'
        return res
    v_light = extract_envelope(light_ms1.mz_array, light_ms1.intensity_array,
                               light_centers, tol_ppm)
    res.light_envelope = [float(x) for x in v_light]
    if not np.any(v_light):
        res.skip_reason = 'light_envelope_empty'
        return res
    if v_light[0] == 0:
        res.skip_reason = 'light_mono_missing'
        return res

    # ── n_P=0 → 跳过拟合 ─────────────────────────────────────
    if n_P == 0:
        res.skip_reason = 'n_P_zero'
        return res

    # ── 对 fullP / zeroP 各跑一套, 取 max(cosine) 更高者 ────────
    sources = [
        ('fullP', _safe_int(psm_row.get('fullP_heavy_spec_id'))),
        ('zeroP', _safe_int(psm_row.get('zeroP_heavy_spec_id'))),
    ]
    best = None  # (max_cos, source_name, heavy_ms1_scan, cosine_curve, k_best)
    heavy_skip = None

    for name, hid in sources:
        if hid is None:
            continue
        if hid == light_ms2_scan:
            heavy_skip = heavy_skip or 'self_scan_conflict'
            continue
        try:
            heavy_ms2 = reader.get_spectrum(hid)
        except KeyError:
            heavy_skip = heavy_skip or 'heavy_ms2_not_found'
            continue
        if not heavy_ms2.precursor_scan:
            heavy_skip = heavy_skip or 'heavy_precursor_zero'
            continue
        try:
            heavy_ms1 = reader.get_spectrum(heavy_ms2.precursor_scan)
        except KeyError:
            heavy_skip = heavy_skip or 'heavy_ms1_not_found'
            continue
        z_heavy = max(heavy_ms2.charge or z_light, 1)

        curve = []
        for k in range(n_P + 1):
            dm = sc.delta_m_total(n_K, n_R, k)
            mono_h = (light_neutral + dm) / z_heavy + sc.PROTON
            centers = [mono_h + i * sc.NEUTRON / z_heavy
                       for i in range(n_envelope)]
            v_h = extract_envelope(heavy_ms1.mz_array,
                                   heavy_ms1.intensity_array, centers, tol_ppm)
            curve.append(_cosine(v_light, v_h))

        k_best = int(np.argmax(curve))   # 并列取较小 k (argmax 默认)
        max_cos = curve[k_best]
        cand = (max_cos, name, heavy_ms2.precursor_scan, curve, k_best)
        if best is None or max_cos > best[0]:
            best = cand

    if best is None:
        res.skip_reason = heavy_skip or 'heavy_ms2_not_found'
        return res

    _, name, h_ms1, curve, k_best = best
    res.heavy_source = name
    res.heavy_ms1_scan = h_ms1
    res.cosine_curve = [float(c) for c in curve]
    res.k_best = k_best
    res.p_efficiency = k_best / n_P
    return res
```

- [ ] **Step 4: 运行验证通过**

Run: `python3 -m pytest p_label_efficiency/tests/test_fit.py -v`
Expected: PASS (6 passed)

- [ ] **Step 5: 提交**

```bash
git add p_label_efficiency/fit.py p_label_efficiency/tests/test_fit.py
git commit -m "FEAT: p_label_efficiency fit_psm — cosine 曲线 + 选 k + 选 fullP/zeroP

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 6: config.ini + main.py CLI 胶水

**Files:**
- Create: `p_label_efficiency/config.ini`
- Create: `p_label_efficiency/main.py`

main 把 `File_Name` → raw → `{raw}.pfb`, 按 raw 分组复用同一 PfbReader, 逐行 fit, 追加列写出.

- [ ] **Step 1: 写 config.ini**

Create `p_label_efficiency/config.ini`:

```ini
[input]
silac_csv = ../SILAC_mix.csv

[pfb]
dir = ../pfb/
filename_pattern = {raw}.pfb
intensity_dtype = d                 ; d=double(默认) / f=float; 见 docs/PFB.md 字宽说明

[envelope]
n_peaks = 6
tol_ppm = 20.0

[output]
outfile = p_label_efficiency.csv
```

- [ ] **Step 2: 写 main.py**

Create `p_label_efficiency/main.py`:

```python
"""CLI: 读 SILAC_mix.csv → 每行 fit_psm → 追加列写出新 csv.

用法:
    python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini
"""
import argparse
import configparser
import logging
import os

import pandas as pd
from rich.logging import RichHandler
from rich.progress import Progress

from .pfb_reader import PfbReader
from .fit import fit_psm

OUTPUT_COLS = [
    'light_ms1_scan', 'heavy_ms1_scan', 'heavy_source', 'light_envelope',
    'n_P', 'cosine_curve', 'k_best', 'p_efficiency', 'skip_reason',
]


def raw_from_filename(file_name: str) -> str:
    """'LUMOS2_..._17.55699.55699.3.0.dta' → 'LUMOS2_..._17'."""
    return str(file_name).split('.')[0]


def _fmt_floats(vals):
    if vals is None:
        return ''
    return ';'.join(f'{float(x):.6g}' for x in vals)


def run(config):
    silac_csv = config['input']['silac_csv']
    pfb_dir = config['pfb']['dir']
    pattern = config['pfb'].get('filename_pattern', '{raw}.pfb')
    intensity_dtype = config['pfb'].get('intensity_dtype', 'd')
    tol_ppm = config.getfloat('envelope', 'tol_ppm', fallback=20.0)
    n_peaks = config.getint('envelope', 'n_peaks', fallback=6)
    outfile = config['output']['outfile']

    df = pd.read_csv(silac_csv)
    logging.info("读取 %d 行 PSM 从 %s", len(df), silac_csv)

    readers = {}  # raw -> PfbReader (按 raw 复用)
    out_rows = []

    with Progress() as progress:
        task = progress.add_task("[cyan]Fitting...", total=len(df))
        for _, row in df.iterrows():
            row_d = row.to_dict()
            raw = raw_from_filename(row_d['File_Name'])

            if raw not in readers:
                pfb_path = os.path.join(pfb_dir, pattern.format(raw=raw))
                if not os.path.exists(pfb_path):
                    readers[raw] = None
                    logging.warning("缺 PFB: %s", pfb_path)
                else:
                    readers[raw] = PfbReader(pfb_path,
                                             intensity_dtype=intensity_dtype)
            reader = readers[raw]

            if reader is None:
                res_d = {c: None for c in OUTPUT_COLS}
                res_d['skip_reason'] = 'pfb_not_found'
                res_d['n_P'] = str(row_d.get('Sequence', '')).count('P')
            else:
                res = fit_psm(row_d, reader, n_envelope=n_peaks,
                              tol_ppm=tol_ppm)
                res_d = {
                    'light_ms1_scan': res.light_ms1_scan,
                    'heavy_ms1_scan': res.heavy_ms1_scan,
                    'heavy_source': res.heavy_source,
                    'light_envelope': _fmt_floats(res.light_envelope),
                    'n_P': res.n_P,
                    'cosine_curve': _fmt_floats(res.cosine_curve),
                    'k_best': res.k_best,
                    'p_efficiency': res.p_efficiency,
                    'skip_reason': res.skip_reason,
                }
            row_d.update(res_d)
            out_rows.append(row_d)
            progress.update(task, advance=1)

    for r in readers.values():
        if r is not None:
            r.close()

    pd.DataFrame(out_rows).to_csv(outfile, index=False)
    logging.info("写出 %s", outfile)
    print(f"结果已保存到 {outfile}")


def main():
    parser = argparse.ArgumentParser(description='P 重标效率拟合')
    parser.add_argument('--configpath',
                        default='p_label_efficiency/config.ini')
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, handlers=[RichHandler()])
    config = configparser.ConfigParser(inline_comment_prefixes=(';',))
    config.read(args.configpath)
    run(config)


if __name__ == '__main__':
    main()
```

- [ ] **Step 3: 烟雾测试 — 用构造 PFB + 临时 csv 跑通 main.run**

Create `p_label_efficiency/tests/test_main_smoke.py`:

```python
import os
import configparser
import pandas as pd
from p_label_efficiency.tests.pfb_builder import build_pfb
from p_label_efficiency import main as m
from p_label_efficiency import shift_calc as sc


def test_end_to_end(tmp_path):
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_l = light_neutral / z + sc.PROTON
    light_mz = [mono_l + i * sc.NEUTRON / z for i in range(6)]
    inten = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h + i * sc.NEUTRON / z for i in range(6)]

    raw = 'RAWX'
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    build_pfb(os.path.join(pfb_dir, f'{raw}.pfb'), [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0, 'mz': light_mz,
         'intensity': inten},
        {'scan': 2, 'ms_level': 1, 'rt': 10.1, 'mz': heavy_mz,
         'intensity': inten},
        {'scan': 10, 'ms_level': 2, 'rt': 10.0, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 1, 'mono_mz': mono_l},
        {'scan': 20, 'ms_level': 2, 'rt': 10.1, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 2, 'mono_mz': mono_h},
    ])

    csv_in = os.path.join(tmp_path, 'SILAC_mix.csv')
    pd.DataFrame([{
        'File_Name': f'{raw}.10.10.{z}.0.dta', 'Scan_No': 10,
        'Exp.MH+': mh, 'Charge': z, 'Sequence': 'AAPGK', 'Modification': '',
        'fullP_heavy_spec_id': 20, 'zeroP_heavy_spec_id': '',
    }]).to_csv(csv_in, index=False)

    out = os.path.join(tmp_path, 'out.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
    })
    m.run(cfg)

    res = pd.read_csv(out)
    assert res.loc[0, 'k_best'] == 1
    assert res.loc[0, 'p_efficiency'] == 1.0
    assert res.loc[0, 'heavy_source'] == 'fullP'
    assert pd.isna(res.loc[0, 'skip_reason']) or res.loc[0, 'skip_reason'] == ''
```

- [ ] **Step 4: 运行烟雾测试**

Run: `python3 -m pytest p_label_efficiency/tests/test_main_smoke.py -v`
Expected: PASS (1 passed)

- [ ] **Step 5: 全量测试**

Run: `python3 -m pytest p_label_efficiency/tests/ -v`
Expected: PASS (全部, 约 22 passed)

- [ ] **Step 6: 提交**

```bash
git add p_label_efficiency/config.ini p_label_efficiency/main.py \
        p_label_efficiency/tests/test_main_smoke.py
git commit -m "FEAT: p_label_efficiency main + config — CSV↔fit I/O 胶水 + 端到端烟雾测试

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 7: README 与 Makefile 入口 (文档)

**Files:**
- Create: `p_label_efficiency/README.md`
- Modify: `Makefile`

- [ ] **Step 1: 写 README**

Create `p_label_efficiency/README.md`:

```markdown
# p_label_efficiency — P 重标效率拟合

独立下游工具: 读上游 `SILAC_mix.csv` + PFB 谱图, 对每条 PSM 拟合脯氨酸 P 的
¹³C 重标个数 k, 输出 `p_efficiency = k_best / n_P`.

设计: `docs/superpowers/specs/2026-06-05-p-labeling-efficiency-design.md`

## 运行

1. 先用上游 `main.py` 生成 `SILAC_mix.csv`.
2. 准备 PFB: 每个 raw 一个 `{raw}.pfb`, 放在 `config.ini` 的 `[pfb] dir`.
3. 跑:

       python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini

## 测试

    python3 -m pytest p_label_efficiency/tests/ -v

## 输出列 (追加在原 csv 后)

light_ms1_scan, heavy_ms1_scan, heavy_source, light_envelope, n_P,
cosine_curve, k_best, p_efficiency, skip_reason
```

- [ ] **Step 2: 加 Makefile 目标**

Modify `Makefile` — 在 `clean:` 目标前追加:

```makefile
plabel:
	python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini

test-plabel:
	python3 -m pytest p_label_efficiency/tests/ -v

```

并在 `.PHONY:` 行追加目标名:

```makefile
.PHONY: clean run plabel test-plabel
```

- [ ] **Step 3: 提交**

```bash
git add p_label_efficiency/README.md Makefile
git commit -m "DOC: p_label_efficiency README + Makefile 入口

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 8: 真实数据校验 (人工, 需要 PFB + SILAC_mix.csv)

> 此任务依赖真实 `.pfb` 与已生成的 `SILAC_mix.csv`, 不在 CI 自动跑. 是上线前的人工 sanity.

- [ ] **Step 1: 校验 intensity 字宽**

拿一个真实 `.pfb`, 用 `intensity_dtype='d'` 读一张已知 MS1, 抽查强度量级合理 (正数, 非天文数字).
若强度异常 (NaN/超大/负), 改 `config.ini` 的 `intensity_dtype = f` 重试.
记录正确值.

- [ ] **Step 2: 校验 addr_list 索引假设**

PfbReader 已用 property 的 Scan 字段建真实映射 (不依赖 scan==index+1). 抽查:
```python
from p_label_efficiency.pfb_reader import PfbReader
r = PfbReader('../pfb/<raw>.pfb')
s = r.get_spectrum(<已知scan>)
print(s.scan_no, s.ms_level, len(s.mz_array))
```
确认 `s.scan_no == 请求的 scan`.

- [ ] **Step 3: 端到端跑一小批**

从真实 `SILAC_mix.csv` 取前若干行 (含 P>0 的) 存成小 csv, 指到真实 PFB, 跑 `make plabel`.
抽查输出: `skip_reason` 分布是否合理; 已知近 100% 重标的 PSM 的 `cosine_curve` 是否
在 k=n_P 处最大.

- [ ] **Step 4: 确认 Exp.MH+ 未含 SILAC / Modification 不重复计**

抽一条已知 PSM, 手算 `light_neutral = Exp.MH+ - PROTON` 是否等于该肽段轻标
(未标记) 的中性单同位素质量 (用 `pyteomics.mass`). 若 `Exp.MH+` 已含标记或
`Modification` 里含 SILAC, 会重复计 Δm — 此时需在 fit 里扣除, 并回到设计复审.

---

## Self-Review (写完检查, 见末尾)
