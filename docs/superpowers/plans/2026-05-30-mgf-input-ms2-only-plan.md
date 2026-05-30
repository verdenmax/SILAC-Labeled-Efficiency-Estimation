# MGF 输入 + ms2-only 重构 实现计划

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 把谱图输入格式从 mzML 切换到 pFind 转的 MGF, 同时彻底删除所有 ms1 计算相关代码 (字段 / 函数 / 配置 / 文档), 让流程对外只暴露 ms2 端的 fullP / zeroP 双策略输出。

**Architecture:** `spec_cache_util.SpectrumCache` 内部数据结构改成扁平 dict (`{scan_id, title, mz_array, intensity_array, rt_min, pepmass, charge}`), 用 `pyteomics.mgf.read` 替代 `mzml.PreIndexedMzML`; main.py 删 ms1 拿取/打分调用, 改读扁平 dict 字段; 算法 (b/y 离子, ms2 cosine, 候选窗口) 完全不动, 仅切数据源。

**Tech Stack:** Python 3, pyteomics (mgf), pandas, rich, multiprocessing (现有)

**Spec:** `docs/superpowers/specs/2026-05-30-mgf-input-ms2-only-design.md`

---

## 前置条件 (Prerequisites)

1. **环境**: 项目已激活 conda 环境 (含 pyteomics / pandas / rich / IsoSpecPy)
2. **测试数据**:
   - **必有** (本仓库已带): `/run/media/verden/D/pfind/guangshan/RAW/double_13c/LUMOS2_20220701_XP_ZY_MC2_155_Mix_1_F1_R1.mgf` — 用作 mgf 解析烟测
   - **VFQPSHAGR scan 7462 验证固件** (本仓库已带): `spec/peaks_7462.tsv`, `spec/peaks_7545.tsv`, `spec/peaks_7568.tsv` — 用作端到端 cosine 数字回归 (本计划构造合成 mgf 喂给 main 路径, 不依赖用户先转 mzML→MGF)
3. **可选** (做全流程真实回归才需要): 用户用 msconvert 把 `LUMOS2_20230109_XP_DJL_2.mzML` 转成 `LUMOS2_20230109_XP_DJL_2.mgf` (`msconvert --mgf --filter "peakPicking vendor msLevel=1-" LUMOS2_20230109_XP_DJL_2.mzML`); 若没转, T11 仍可用 spec/ 固件做窄回归

## 文件结构 (File Plan)

| 文件 | 操作 | 责任 |
|---|---|---|
| `spec_cache_util.py` | 整文件重写 (~200 → ~120 行) | MGF reader + 扁平 dict 缓存; 删 ms1 字段/方法/save_result |
| `main.py` | 修改 (3 处函数体) | 删 ms1 调用, 改读扁平 dict, 删 abundance_threshold 入口 |
| `spec_match_util.py` | 整文件删 | 7 函数全 ms1 辅助, 主流程已无依赖 |
| `spec_util.py` | 删 `calc_peptide_isotopic_mass` (其它保留) | ms1 同位素分布生成已不需要 |
| `config.ini` | 修改 | `.mzML` → `.mgf`, 删 `abundance_threshold` |
| `dump_spec.py` | 整文件重写 | 升级到 MGF 版本, 调试用 |
| `重标筛选策略.md` | 修改 | 删 ms1 字段说明, 改 mzML→MGF, 字段数 21→17 |

## 任务列表 (10 + 1 验证)

| # | Task | 改动文件 | Commit |
|---|---|---|---|
| 1 | 烟测前置: pyteomics mgf 解析能跑 + 正则提取 scan id | — (验证) | — |
| 2 | 重写 spec_cache_util.py | spec_cache_util.py | REFACTOR-1 |
| 3 | 简化 multiprocess_row 删 ms1 | main.py | REFACTOR-2 |
| 4 | 重构 handle_peptide 改扁平 dict | main.py | REFACTOR-3 |
| 5 | 简化 main() 删 abundance_threshold 入口 | main.py | REFACTOR-4 |
| 6 | 删 spec_match_util.py 整文件 | spec_match_util.py | REFACTOR-5 |
| 7 | 删 spec_util.calc_peptide_isotopic_mass | spec_util.py | REFACTOR-6 |
| 8 | config.ini 改后缀 + 删 abundance_threshold | config.ini | FEAT-1 |
| 9 | 升级 dump_spec.py 到 MGF | dump_spec.py | FEAT-2 |
| 10 | 同步 重标筛选策略.md | 重标筛选策略.md | DOC-1 |
| 11 | 端到端验证: VFQPSHAGR scan 7462 回归 | — (验证) | — |

---

## Task 1: 烟测前置 (无 commit, 5 分钟)

**目的**: 验证后续要用的 pyteomics 解析 + 正则提取 scan id 在真实样例 mgf 上能跑通, 避免重构后再排查解析问题。

**Files**: 无 (只跑命令)

- [ ] **Step 1**: 跑解析烟测

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 -c "
from pyteomics import mgf
import re
SAMPLE = '/run/media/verden/D/pfind/guangshan/RAW/double_13c/LUMOS2_20220701_XP_ZY_MC2_155_Mix_1_F1_R1.mgf'
pat = re.compile(r'^(.+?)\.(\d+)\.(\d+)\.(\d+)')
with mgf.read(SAMPLE) as r:
    for i, s in enumerate(r):
        if i >= 3: break
        p = s['params']
        title = p['title']
        m = pat.match(title)
        print('--- spec', i, '---')
        print('  stem      :', m.group(1) if m else 'FAIL')
        print('  scan_id   :', int(m.group(2)) if m else 'FAIL')
        print('  charge    :', int(p['charge'][0]))
        print('  pepmass   :', p['pepmass'][0])
        print('  rt_min    :', p['rtinseconds'] / 60.0)
        print('  n_peaks   :', len(s['m/z array']))
"
```

**Expected output** (前 3 个谱图):
- 每个都打印 6 行, 字段都不是 FAIL
- 例如 spec 0: `stem = LUMOS2_..._F1_R1`, `scan_id = 3`, `charge = 2`, `pepmass = 319.045...`, `rt_min ≈ 0.0086`, `n_peaks > 0`

如果失败: pyteomics 没装好 (`pip list | grep pyteomics`), 或样例 mgf 路径不对; **不要继续后面 task**。

---

## Task 2: 重写 spec_cache_util.py

**Files:**
- Modify (full rewrite): `spec_cache_util.py`

**Architecture decision** (写入文件顶 docstring):
- 一律读 MGF, 不再支持 mzML
- 内部 dict 是扁平结构, 不存 pyteomics 嵌套对象
- 删 ms1 全部字段 / 方法 / cache 兼容; 旧 mzml `.cache` 文件保留在磁盘不冲突 (新文件用 `_mgf.cache` 后缀)

- [ ] **Step 1**: 整文件用以下内容覆盖

```python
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
            'mz_array': list[float],
            'intensity_array': list[float],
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

                rt_sec = params.get('rtinseconds', 0.0)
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
                                 min_mz_offset, max_mz_offset, window=0.4):
        """返回扫描号 scan_id 时间前后 window 分钟内、母离子 m/z 落入指定窗口的所有谱图.

        参数:
            min_mz_offset: 相对 target pepmass 的最小偏移 (Da). 实际下限 = target_mz + min_mz_offset
            max_mz_offset: 相对 target pepmass 的最大偏移 (Da). 实际上限 = target_mz + max_mz_offset
            window:        保留时间窗口 (分钟, ±)

        典型调用 (覆盖 fullP / zeroP 并集):
            zero_p_shift = (n_K*6.020132 + n_R*10.008275) / charge
            full_p_shift = (n_K*6.020132 + n_R*10.008275 + n_P*6.013813) / charge
            min_mz_offset = max(0, zero_p_shift - 10)
            max_mz_offset = full_p_shift + 10
        """
        target_spec = self.get_ms2_spec(scan_id, file_name)
        if target_spec is None:
            raise ValueError(f"找不到扫描号 {scan_id}")

        target_time = target_spec['rt_min']
        target_mz = target_spec['pepmass']
        target_charge = target_spec['charge']

        min_mz = target_mz + min_mz_offset
        max_mz = target_mz + max_mz_offset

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
            dt = abs(tot_spec['rt_min'] - target_time)
            if dt <= window:
                if min_mz <= tot_spec['pepmass'] <= max_mz:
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
            dt = abs(tot_spec['rt_min'] - target_time)
            if dt <= window:
                if min_mz <= tot_spec['pepmass'] <= max_mz:
                    result.append(tot_spec)
            else:
                break

        return target_spec, result
```

- [ ] **Step 2**: 跑模块导入烟测, 确认无语法错误

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 -c "import spec_cache_util; print('OK', dir(spec_cache_util.SpectrumCache))"
```

**Expected**:
- 不报 SyntaxError / ImportError
- 输出含 `add_light_ms2_spec`, `get_ms2_spec`, `get_spectra_near_scan_id`, `ms2scanid_to_spec` 等
- **不含** `add_spec`, `save_result`, `get_ms1spectrum_by_ms2scan_id`, `ms1scanid_to_spec`, `ms2id_to_ms1id`

- [ ] **Step 3**: 跑加载烟测, 用 Task 1 的样例 mgf

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
# 先清 cache 防止旧 mzml cache 混入 (这一步实际不会, 新代码用 _mgf.cache 后缀)
SAMPLE='/run/media/verden/D/pfind/guangshan/RAW/double_13c/LUMOS2_20220701_XP_ZY_MC2_155_Mix_1_F1_R1.mgf'
python3 -c "
import logging, spec_cache_util
logging.basicConfig(level=logging.INFO)
sc = spec_cache_util.SpectrumCache(['$SAMPLE'])
file_stem = 'LUMOS2_20220701_XP_ZY_MC2_155_Mix_1_F1_R1'
n_specs = len(sc.ms2scanid_to_spec[file_stem])
print('n_specs =', n_specs)
some_scan = next(iter(sc.ms2scanid_to_spec[file_stem]))
spec = sc.get_ms2_spec(some_scan, file_stem)
print('keys =', sorted(spec.keys()))
print('scan_id =', spec['scan_id'], 'pepmass =', spec['pepmass'],
      'charge =', spec['charge'], 'rt_min =', spec['rt_min'],
      'n_peaks =', len(spec['mz_array']))
"
```

**Expected**:
- 首次跑约几秒到十几秒 (mgf 加载)
- `n_specs > 0`
- `keys = ['charge', 'intensity_array', 'mz_array', 'pepmass', 'rt_min', 'scan_id', 'title']`
- 各字段类型正确 (scan_id 是 int, pepmass 是 float, n_peaks > 0)

- [ ] **Step 4**: 第二次跑同样命令, 验证 cache hit

```bash
# 重跑上面同一段 python3 -c "..."
ls -lh /run/media/verden/D/pfind/guangshan/RAW/double_13c/*_mgf.cache
```

**Expected**:
- 第二次跑显著快 (从 mgf 直接读 → 从 pickle cache 读)
- 日志含 "存在cache, 加载cache"
- 磁盘上有 `..._mgf.cache` 文件

- [ ] **Step 5**: Commit

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
git add spec_cache_util.py
git commit -m "REFACTOR: spec_cache_util 改读 MGF, 数据结构改扁平 dict, 删 ms1

- _load_all_mgf 取代 _load_all_spectra, 用 pyteomics.mgf.read
- spec dict 改 7 字段扁平结构 (scan_id/title/mz_array/intensity_array/rt_min/pepmass/charge)
- _extract_scan_from_title 用正则匹配 pFind / msconvert 两种 TITLE
- cache 后缀改 _mgf.cache 与旧 mzml cache 隔离
- 删: ms1scanid_to_spec, ms2id_to_ms1id, get_ms1spectrum_by_ms2scan_id,
      add_spec, save_result, _save_spec, _extract_scan_number

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 3: 简化 main.multiprocess_row (删 ms1 计算)

**Files:**
- Modify: `main.py` (函数 `multiprocess_row`, line 30-194)

**Goal**: 函数签名删 4 个参数 (`mz_array`, `intensity_array`, `abundance_threshold`, `modification_composition`); `_score_strategy` 内部删 ms1 同位素拟合段; `_empty_strategy_block` 删 `ms1_score` / `ms1_cos` 两字段; `light_spec_array[2]` 含义不变 (轻标 pepmass)。

- [ ] **Step 1**: 在 `main.py` 顶部找到 `import spec_match_util` 这一行, 删除

```python
# 删除这一行:
import spec_match_util
```

- [ ] **Step 2**: 替换整个 `multiprocess_row` 函数 (line 30-194) 为以下版本

```python
# NOTE: 多进程，处理这一行的数据
def multiprocess_row(row, modification_map,
                     light_spec_array,
                     candidate_array, tol_ppm
                     ):
    """对单条轻标 PSM 同时跑 fullP 与 zeroP 两套打分.

    输出共享字段 (3):
        abundance        - 序列里 P 残基个数
        light_match_len  - 轻标谱图中实测匹配到的 b/y 离子数
        strategy         - 'distinct' (P>0 两策略不同) / 'shared' (P=0 两策略等价)

    输出 fullP_* / zeroP_* 各 7 字段:
        n_candidates / expected_heavy_mz / ms2_cos /
        heavy_match_len / heavy_spec_id / actual_heavy_mz / mz_delta

    P == 0 时, fullP 与 zeroP 数学上完全相同 (没 P 可重标),
    strategy='shared', 只填 fullP_* 这一组, zeroP_* 全部 None,
    避免下游统计重复计数.
    """
    sequence = row['Sequence']
    charge = row['Charge']
    modification = row['Modification']

    # 轻标母离子实测 m/z (来自 MGF PEPMASS)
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
```

- [ ] **Step 3**: 跑 import 烟测 (handle_peptide 此时还没改, 会报错但 multiprocess_row 应能单独验证)

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 -c "
import importlib, sys
# multiprocess_row 单独烟测: 用合成 candidate_array 跑一次
sys.path.insert(0, '.')
# 暂时跳过 main.py 顶层 (因为 handle_peptide 还引用 ms1), 直接构造 sm
import types
m = types.ModuleType('main_sub')
exec(open('main.py').read().replace('import spec_match_util', '').split('def handle_peptide')[0], m.__dict__)
print('multiprocess_row signature:', m.multiprocess_row.__code__.co_varnames[:m.multiprocess_row.__code__.co_argcount])
"
```

**Expected**:
- 输出 `multiprocess_row signature: ('row', 'modification_map', 'light_spec_array', 'candidate_array', 'tol_ppm')` — 5 个参数, 不再有 `mz_array`, `intensity_array`, `abundance_threshold`, `modification_composition`

- [ ] **Step 4**: Commit

```bash
git add main.py
git commit -m "REFACTOR: multiprocess_row 删 ms1 计算, 签名从 9 参数减到 5

- 函数签名去掉 mz_array, intensity_array, abundance_threshold, modification_composition
- _score_strategy 删 calc_peptide_isotopic_mass + match_isotopic_pattern 调用
- _empty_strategy_block 删 ms1_score / ms1_cos 字段
- 输出每策略字段从 9 个减到 7 个 (drop ms1_score / ms1_cos)
- import 删 spec_match_util

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 4: 重构 main.handle_peptide (适配扁平 dict, 删 ms1 谱图获取)

**Files:**
- Modify: `main.py` (函数 `handle_peptide`, line 197-415)

**Goal**: 删 ms1 谱图获取 (`get_ms1spectrum_by_ms2scan_id`); 删 `modification_composition` 计算 (只 ms1 用); 改 `light_spec_array` / `candidate_array` 用扁平 dict 字段; `multiprocess_tasks` 传 5 个参数与 Task 3 签名对齐。

- [ ] **Step 1**: 替换整个 `handle_peptide` 函数为以下版本

```python
def handle_peptide(pfind_filered_path,
                   modificationParser,
                   spec_cache, check_point_file,
                   retent_time_rol, mass_rol,
                   tol_ppm
                   ):

    logging.info("处理 {} 文件".format(pfind_filered_path))
    df = pd.read_csv(pfind_filered_path, sep='\t')

    # 筛选出轻标的行
    df = spec_util.filter_label_light(df)

    # 把所有轻标 ms2 scan_id 注册到 spec_cache,
    # 这样 get_spectra_near_scan_id 才能真正跳过其他轻标 ms2 谱图,
    # 避免重标候选里混入其他轻标 PSM.
    for _, row in df.iterrows():
        spec_filename, ms2id = (
            spec_util.pFind_Filtered_FileName_to_scanid_filename(
                row['File_Name']))
        spec_cache.add_light_ms2_spec(ms2id, spec_filename)

    # 处理 checkpoint
    if os.path.exists(check_point_file):
        with open(check_point_file, 'rb') as f:
            processed_rows = pickle.load(f)
    else:
        processed_rows = []

    processed_ids = set(
        row['File_Name'] for row in processed_rows
    )

    check_point_save_every = 200000
    check_point_count = 0

    with Progress() as progress:
        rich_task_progress = progress.add_task(
            "[cyan]Processing...", total=len(df))

        logging.info("所有任务: {} ,加载的任务 {}".format(len(df), len(processed_ids)))

        multiprocess_tasks = []

        for _, row in df.iterrows():
            filename = row['File_Name']
            modification = row['Modification']
            sequence = row['Sequence']
            charge = row['Charge']

            row_id = row['File_Name']

            if row_id in processed_ids:
                progress.update(rich_task_progress, advance=1)
                continue

            if spec_util.check_modify(modification, modificationParser):
                progress.update(rich_task_progress, advance=1)
                continue

            # b/y 离子计算需要修饰组成 map
            modification_map = spec_util.modification_to_compositon_map(
                modification, modificationParser)

            # 从文件名中获得谱图号和谱图文件名
            spec_filename, ms2id = (
                spec_util.pFind_Filtered_FileName_to_scanid_filename(filename))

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

            min_mz_offset = max(0.0, zero_p_shift - 10.0)
            max_mz_offset = full_p_shift + 10.0

            # 获得相邻的扫描 (返回扁平 dict)
            try:
                target_spec, near_spec = spec_cache.get_spectra_near_scan_id(
                    scan_id=int(ms2id),
                    file_name=spec_filename,
                    min_mz_offset=min_mz_offset,
                    max_mz_offset=max_mz_offset,
                    window=retent_time_rol)
            except ValueError as e:
                logging.warning(
                    "找不到 {} scan={} 谱图 ({}), 跳过该 PSM".format(
                        spec_filename, ms2id, e))
                progress.update(rich_task_progress, advance=1)
                continue

            # 轻标谱图三元组 (mz_array, intensity_array, pepmass)
            light_spec_array = (
                target_spec['mz_array'],
                target_spec['intensity_array'],
                target_spec['pepmass'],
            )

            # 候选谱图 dict, key 用 scan_id (int)
            candidate_array = {}
            for spec in near_spec:
                candidate_array[spec['scan_id']] = (
                    spec['mz_array'],
                    spec['intensity_array'],
                    spec['pepmass'],
                )

            # 任务参数与 multiprocess_row 签名对齐: 5 个
            multiprocess_tasks.append((row, modification_map,
                                       light_spec_array, candidate_array,
                                       tol_ppm
                                       ))

        logging.info("剩余任务数: {}".format(len(multiprocess_tasks)))

        # 进行多进程
        with ProcessPoolExecutor(max_workers=25) as executor:
            futures = [executor.submit(multiprocess_row, *task)
                       for task in multiprocess_tasks]

            for future in as_completed(futures):
                row = future.result()

                processed_rows.append(row)
                check_point_count += 1

                if check_point_count % check_point_save_every == 0:
                    progress.update(rich_task_progress,
                                    advance=check_point_save_every)
                    with open(check_point_file, 'wb') as f:
                        pickle.dump(processed_rows, f)

        # 最后一次, 更新剩余的
        progress.update(rich_task_progress,
                        advance=check_point_count % check_point_save_every)

    results_df = pd.DataFrame(processed_rows)

    return results_df
```

- [ ] **Step 2**: 跑 import 烟测 (main() 还没改, 暂时不能完整调 main; 但 handle_peptide 应能 import)

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 -c "
import ast
src = open('main.py').read()
tree = ast.parse(src)
# 找 handle_peptide 函数, 看参数
for n in ast.walk(tree):
    if isinstance(n, ast.FunctionDef) and n.name == 'handle_peptide':
        args = [a.arg for a in n.args.args]
        print('handle_peptide args:', args)
        break
"
```

**Expected**:
- `handle_peptide args: ['pfind_filered_path', 'modificationParser', 'spec_cache', 'check_point_file', 'retent_time_rol', 'mass_rol', 'tol_ppm']` — 7 个参数, 没有 `abundance_threshold`

- [ ] **Step 3**: Commit

```bash
git add main.py
git commit -m "REFACTOR: handle_peptide 适配扁平 dict, 删 ms1 谱图获取

- 删 get_ms1spectrum_by_ms2scan_id 调用 + ms1 谱图缺失检查
- 删 modification_composition 计算 (只 ms1 用)
- light_spec_array 改读 target_spec['mz_array'] 等扁平字段
- candidate_array key 改用 spec['scan_id'] (int), value 三元组结构不变
- get_spectra_near_scan_id 用 try/except 包, 找不到谱图时 warning + 跳过
- multiprocess_tasks 参数与新 multiprocess_row 签名对齐 (5 参数)
- 函数签名删 abundance_threshold

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 5: 简化 main.main() (删 abundance_threshold 配置入口)

**Files:**
- Modify: `main.py` (函数 `main`, line 418-475)

- [ ] **Step 1**: 找到 `main()` 函数中如下两段并删除:

删 line ~449-451 (3 行):
```python
    # 丰度的门槛 abundance_threshold
    abundance_threshold = config.getfloat(
        'config', 'abundance_threshold', fallback=0.01)
```

删 `handle_peptide` 调用中的 `abundance_threshold` 参数 (line ~465):
将
```python
    results_df = handle_peptide(pfind_filered_path, abundance_threshold,
                                modificationParser,
                                spec_cache, check_point_file,
                                retent_time_rol, mass_rol,
                                tol_ppm
                                )
```
改成
```python
    results_df = handle_peptide(pfind_filered_path,
                                modificationParser,
                                spec_cache, check_point_file,
                                retent_time_rol, mass_rol,
                                tol_ppm
                                )
```

- [ ] **Step 2**: 跑全模块 import 烟测

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 -c "
import main
print('OK: main module imports')
print('  handle_peptide argcount:', main.handle_peptide.__code__.co_argcount)
print('  multiprocess_row argcount:', main.multiprocess_row.__code__.co_argcount)
"
```

**Expected**:
- 无 ImportError / NameError
- `handle_peptide argcount: 7`
- `multiprocess_row argcount: 5`

- [ ] **Step 3**: 跑 main 帮助页, 确认 argparse 还能正常初始化

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 main.py --help
```

**Expected**:
- 打印 argparse 帮助, 显示 `--configpath` 选项, 不报错

- [ ] **Step 4**: Commit

```bash
git add main.py
git commit -m "REFACTOR: main() 删 abundance_threshold 配置读取与传参

handle_peptide 调用签名同步对齐.

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 6: 删 spec_match_util.py 整文件

**Files:**
- Delete: `spec_match_util.py`

**前置检查**: 此前所有 main.py 内引用已在 Task 3 删除 (`import spec_match_util` + `spec_match_util.match_isotopic_pattern` 调用)。

- [ ] **Step 1**: 全仓 grep 确认无残留引用

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
grep -rn 'spec_match_util\|match_isotopic_pattern' --include='*.py' .
```

**Expected**:
- 输出空 (除了 `spec_match_util.py` 自己)
- 如果有任何 .py 文件引用, **停止**, 排查后再删

- [ ] **Step 2**: 删文件

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
git rm spec_match_util.py
```

- [ ] **Step 3**: 跑 main import 验证仍能加载

```bash
python3 -c "import main; print('OK')"
```

**Expected**: 输出 `OK`, 无 ImportError

- [ ] **Step 4**: Commit

```bash
git commit -m "REFACTOR: 删 spec_match_util.py 整文件 (7 个函数全是 ms1 辅助, 主流程无依赖)

删除的函数:
- extract_experimental_peaks (ms1 辅助, 已无人调用)
- filter_top_unique_abundance (同上)
- cosine_similarity (同上, ms2 端自带新实现)
- i2_normalize (同上)
- plot_matched_spectrum / plot_abundance_scores (调试可视化)
- match_isotopic_pattern (ms1 同位素拟合, 主流程已删调用)

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 7: 删 spec_util.calc_peptide_isotopic_mass

**Files:**
- Modify: `spec_util.py` (删函数 line 149-196)

- [ ] **Step 1**: 全仓 grep 确认无残留引用

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
grep -rn 'calc_peptide_isotopic_mass' --include='*.py' .
```

**Expected**: 空输出 (Task 3 已删 multiprocess_row 中的调用)

- [ ] **Step 2**: 打开 `spec_util.py`, 删除整个 `def calc_peptide_isotopic_mass(...)` 函数 (从 `# 会返回不同丰度对应的同位素峰簇` 注释开始, 到 return result 结束, 包括 docstring)

具体: 删 line 148-196 (含 line 148 的空行 + line 149 注释 + 函数体 + line 196 return + 之后空行直到下一函数). 操作完后 `def carbon_counts = {...}` 之前应该有正常的两空行.

- [ ] **Step 3**: 验证其它函数还在

```bash
python3 -c "
import spec_util
expected = ['filter_label_light', 'pFind_Filtered_FileName_to_scanid_filename',
            'check_modify', 'modification_to_compositon',
            'modification_to_compositon_map', 'mass_to_mz',
            'composition_to_formula', 'merge_close_mz',
            'calc_isotopic_mz', 'calc_isotopic_mz_ref', 'count_carbons']
missing = [f for f in expected if not hasattr(spec_util, f)]
print('missing:', missing)
assert not hasattr(spec_util, 'calc_peptide_isotopic_mass'), 'function still exists!'
print('OK: calc_peptide_isotopic_mass deleted, others intact')
"
```

**Expected**: `missing: []` + `OK: calc_peptide_isotopic_mass deleted, others intact`

- [ ] **Step 4**: 检查 main 是否仍能加载

```bash
python3 -c "import main; print('OK')"
```

**Expected**: `OK`

- [ ] **Step 5**: Commit

```bash
git add spec_util.py
git commit -m "REFACTOR: 删 spec_util.calc_peptide_isotopic_mass (ms1 同位素分布生成)

主流程已无 ms1 拟合, 不再需要枚举 fullP/zeroP 两种理论同位素分布.
其它辅助 (mass_to_mz / merge_close_mz / calc_isotopic_mz_ref 等) 保留供 IsoSpecPy 调用.

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 8: 改 config.ini (后缀 .mzML → .mgf, 删 abundance_threshold)

**Files:**
- Modify: `config.ini`

- [ ] **Step 1**: 用 sed 改后缀

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
sed -i 's/\.mzML$/.mgf/' config.ini
grep -E '^file_' config.ini
```

**Expected** (前 5 行示例):
```
file_1 = ./../LUMOS2_20230109_XP_DJL_1.mgf
file_2 = ./../LUMOS2_20230109_XP_DJL_2.mgf
...
```

- [ ] **Step 2**: 删除 `abundance_threshold = 0.99` 这一行

```bash
sed -i '/^abundance_threshold = /d' config.ini
grep -c abundance_threshold config.ini
```

**Expected**: `0` (没了)

- [ ] **Step 3**: 跑完整 config 读取烟测

```bash
python3 -c "
import configparser
c = configparser.ConfigParser()
c.read('config.ini')
print('file_num =', c.getint('raw', 'file_num'))
print('file_1   =', c['raw']['file_1'])
print('config keys:', list(c['config'].keys()))
assert 'abundance_threshold' not in c['config'], 'abundance_threshold still in config!'
print('OK')
"
```

**Expected**: 输出 `file_num = 21`, `file_1 = ./../LUMOS2_20230109_XP_DJL_1.mgf`, config keys 不含 `abundance_threshold`, 最后 `OK`

- [ ] **Step 4**: Commit

```bash
git add config.ini
git commit -m "FEAT: config.ini 改 .mzML → .mgf, 删 abundance_threshold 配置项

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 9: 升级 dump_spec.py 到 MGF 版本

**Files:**
- Modify (rewrite): `dump_spec.py`

**Goal**: 调试工具升级到 MGF; 接口尽量不变 (依旧 `python dump_spec.py <path> <scan_id>`); 元信息部分简化 (没 ms_level / spectrumRef, 用 pepmass / charge / rt_min 代替).

- [ ] **Step 1**: 整文件覆盖为以下内容

```python
"""提取 MGF 中指定 scan 的 m/z & intensity.

用法:
    python dump_spec.py <mgf_path> <scan_id> [--tsv out.tsv] [--limit N | --top N]

示例:
    python dump_spec.py ../LUMOS2_20230109_XP_DJL_2.mgf 7568
    python dump_spec.py ../LUMOS2_20230109_XP_DJL_2.mgf 7568 --tsv peaks_7568.tsv
    python dump_spec.py ../LUMOS2_20230109_XP_DJL_2.mgf 7568 --top 20  # 强度 top 20

scan id 取自 pFind/msconvert TITLE 第 2 段 (正则匹配).
"""
import argparse
import re
import sys
from pyteomics import mgf


_TITLE_PAT = re.compile(r'^(.+?)\.(\d+)\.(\d+)\.(\d+)')


def extract_scan_id(title):
    m = _TITLE_PAT.match(title)
    return int(m.group(2)) if m else None


def find_spectrum(mgf_path, target_scan):
    with mgf.read(mgf_path) as reader:
        for spectrum in reader:
            title = spectrum['params'].get('title', '')
            if extract_scan_id(title) == target_scan:
                return spectrum
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('mgf', help='MGF 路径')
    ap.add_argument('scan', type=int, help='scan number')
    ap.add_argument('--tsv', help='写出到 TSV 文件 (default: 只打印到 stdout)')
    ap.add_argument('--limit', type=int, help='只打前 N 根 (按 m/z 升序)')
    ap.add_argument('--top', type=int, help='只打强度 top N (降序)')
    args = ap.parse_args()

    spec = find_spectrum(args.mgf, args.scan)
    if spec is None:
        print(f'!! 找不到 scan={args.scan}', file=sys.stderr)
        sys.exit(1)

    mz = spec['m/z array']
    intensity = spec['intensity array']
    n = len(mz)
    params = spec['params']

    pepmass = params.get('pepmass')
    pepmass_val = float(pepmass[0]) if pepmass is not None else None
    charge = params.get('charge')
    charge_val = int(charge[0]) if (charge is not None and len(charge) > 0) else None
    rt_sec = params.get('rtinseconds')
    rt_min = (float(rt_sec) / 60.0) if rt_sec is not None else None

    info = [f'scan={args.scan}', f'n_peaks={n}',
            f'pepmass={pepmass_val}', f'charge={charge_val}',
            f'rt_min={rt_min}']
    print('# ' + '  '.join(str(x) for x in info))

    pairs = list(zip(mz, intensity))
    if args.top is not None:
        pairs.sort(key=lambda p: -p[1])
        pairs = pairs[: args.top]
        pairs.sort(key=lambda p: p[0])
    elif args.limit is not None:
        pairs = pairs[: args.limit]

    lines = ['mz\tintensity']
    for m, i in pairs:
        lines.append(f'{m:.6f}\t{i:.4f}')
    out = '\n'.join(lines)

    if args.tsv:
        with open(args.tsv, 'w') as f:
            f.write(out + '\n')
        print(f'# 写入 {args.tsv}  ({len(pairs)} 行)')
    else:
        print(out)


if __name__ == '__main__':
    main()
```

- [ ] **Step 2**: 跑 help 验证

```bash
python3 dump_spec.py --help
```

**Expected**: 显示新的 usage `python dump_spec.py <mgf_path> ...`, 无错误

- [ ] **Step 3**: 用 Task 1 的样例 mgf 跑一个 scan, 验证能取到

```bash
SAMPLE='/run/media/verden/D/pfind/guangshan/RAW/double_13c/LUMOS2_20220701_XP_ZY_MC2_155_Mix_1_F1_R1.mgf'
python3 dump_spec.py "$SAMPLE" 3 --top 5
```

**Expected**:
- 第一行 `# scan=3  n_peaks=...  pepmass=319.045...  charge=2  rt_min=0.0086...`
- 跟着 5 行 (强度 top 5 重排后按 m/z 升序)

- [ ] **Step 4**: Commit

```bash
git add dump_spec.py
git commit -m "FEAT: dump_spec.py 升级到 MGF 版本

- pyteomics.mgf.read 替换 mzml.PreIndexedMzML
- 扫描 TITLE 正则匹配 scan id (兼容 pFind / msconvert)
- 元信息从 ms_level/scanList 换成 pepmass/charge/rt_min
- CLI 接口保持兼容 (--tsv / --limit / --top)

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 10: 同步 重标筛选策略.md

**Files:**
- Modify: `重标筛选策略.md` (多处)

**Goal**: 删 ms1 字段说明 / 改 mzML → MGF / 字段数 21 → 17 / 删 spec_match_util / 改 abundance_threshold 配置。

- [ ] **Step 1**: 先 grep 找出所有需要改的位置, 心里有数

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
grep -n 'ms1\|mzML\|mzml\|abundance_threshold\|spec_match_util\|isotopic_pattern\|calc_peptide_isotopic_mass\|21 个字段\|9 个' 重标筛选策略.md
```

记下所有命中行号, 后面逐个 edit.

- [ ] **Step 2**: 改 line 22 (字段数从 21 → 17)

找:
```
每个 PSM 输出共 **21 个字段** = 3 个共享 + 9 个 `fullP_*` + 9 个 `zeroP_*`。
```
改为:
```
每个 PSM 输出共 **17 个字段** = 3 个共享 + 7 个 `fullP_*` + 7 个 `zeroP_*`。
```

- [ ] **Step 3**: 替换流程图 (line 29-71 整段, 含三反引号开头与结尾)

把原来的 8 步流程图 (line 29-71) 整段替换为以下新流程图. 注意:
- 删去原 [3] (拿 ms1 谱图) 这一步
- 删去原 [7].a (ms1 同位素拟合) 这一子步
- 后续步骤编号顺移 -1
- 字段数 21 → 17, 9+9 → 7+7

新内容:

```
pFind.spectra (全部 PSM)
        │
        ▼
[1] 筛选轻标 PSM (Label 以 1| 开头)
        │
        ▼
[2] 注册所有轻标 ms2 scan_id 进 spec_cache (后续从候选中排除)
        │
        ▼  对每个轻标 PSM:
[3] 计算两套理论重标 m/z 偏移:
    zero_p_shift = (n_K × 6.020132 + n_R × 10.008275) / charge
    full_p_shift = (n_K × 6.020132 + n_R × 10.008275 + n_P × 6.013813) / charge
    (P=0 时 full_p_shift == zero_p_shift)
        │
        ▼
[4] 计算候选窗口 (并集, 一次扫 MGF):
    min_mz_offset = max(0, zero_p_shift - 10)
    max_mz_offset = full_p_shift + 10
        │
        ▼
[5] 在 [target_mz + min_mz_offset, target_mz + max_mz_offset]
    × RT ±retent_time_rol × 同 charge × 排除轻标 ms2id
    挑出候选重标 ms2 谱图集 (含 fullP / zeroP 候选并集)
        │
        ▼
[6] 同时对 fullP / zeroP 两策略各跑一遍:
    a) 按策略算 b/y 离子 (light 共用; heavy 视 include_p_shift 不同)
    b) 把候选合集按各自策略的 ±10 Da 窗口再细分一次
       (fullP_window: [full_p_shift-10, full_p_shift+10],
        zeroP_window: [zero_p_shift-10, zero_p_shift+10])
    c) 对每张本策略候选 ms2 谱图独立算 ms2 cosine
    d) 按 ms2_cos 降序排序, 取第 1 名作为该策略的最佳候选
        │
        ▼
[7] 写入字段: 共享 3 + fullP_* 7 + zeroP_* 7 = 17
    (P=0 时 zeroP_* 全 None, strategy='shared')
```

- [ ] **Step 4**: 改 "共享一次扫盘" 那段 (line ~80-86), 把 mzML 改成 MGF

找:
```
> 用 fullP / zeroP 两策略的 **m/z 窗口并集** 一次扫描 mzML, 拿到候选合集 `candidate_array`.
```
改为:
```
> 用 fullP / zeroP 两策略的 **m/z 窗口并集** 一次扫描 MGF, 拿到候选合集 `candidate_array`.
```

类似地, 其它行的 `mzML` / `mzml` 都改成 `MGF` / `mgf` (用 view 找具体行).

- [ ] **Step 5**: 删除 4.2 节 `ms1 同位素峰簇` (整节)

找 line ~160-170 (`### 4.2 ms1 同位素峰簇` 开头):
```
### 4.2 ms1 同位素峰簇

`calc_peptide_isotopic_mass(seq, modi, charge, abundance_threshold, mod_comp, include_p_shift)`:

...返回 dict `{ key: [(m/z, abundance), ...] }`, key = 该策略下 P 重标个数 (fullP 时 = n_P, zeroP 时 = 0), 只放唯一一条; dict 结构保留是为兼容 `match_isotopic_pattern` 接口。
```

整节删除. 注意若有后续 4.3 节, 改成 4.2.

- [ ] **Step 6**: 改字段说明的总表 (line ~187 行)

找:
```
| **fullP (9)** | `fullP_n_candidates` / `fullP_ms1_score` / `fullP_ms1_cos` / `fullP_expected_heavy_mz` / `fullP_ms2_cos` / `fullP_heavy_match_len` / `fullP_heavy_spec_id` / `fullP_actual_heavy_mz` / `fullP_mz_delta` |
```
改为:
```
| **fullP (7)** | `fullP_n_candidates` / `fullP_expected_heavy_mz` / `fullP_ms2_cos` / `fullP_heavy_match_len` / `fullP_heavy_spec_id` / `fullP_actual_heavy_mz` / `fullP_mz_delta` |
```

同时找紧邻的 zeroP 行:
```
| **zeroP (9)** | `zeroP_n_candidates` / `zeroP_ms1_score` / `zeroP_ms1_cos` / `zeroP_expected_heavy_mz` / `zeroP_ms2_cos` / `zeroP_heavy_match_len` / `zeroP_heavy_spec_id` / `zeroP_actual_heavy_mz` / `zeroP_mz_delta` |
```
改为:
```
| **zeroP (7)** | `zeroP_n_candidates` / `zeroP_expected_heavy_mz` / `zeroP_ms2_cos` / `zeroP_heavy_match_len` / `zeroP_heavy_spec_id` / `zeroP_actual_heavy_mz` / `zeroP_mz_delta` |
```

- [ ] **Step 7**: 删 `### fullP / zeroP 2. *_ms1_score` 和 `### fullP / zeroP 3. *_ms1_cos` 两节 (整节)

它们覆盖 line ~219-244, 包含 `(spec_match_util.py:match_isotopic_pattern)` 引用.

整两节删除. 后续编号重排 (4→2, 5→3, ...).

- [ ] **Step 8**: 改"早过滤"段那条注释 (line ~316), 删 ms1 提及

找:
```
6. **早过滤**: 若 `light_match_len < 4` 跳过本步 ms2 打分, `*_n_candidates = 0` 且 5 个最佳候选字段全填 `None`。此剪枝**仅影响 ms2 端**, ms1 字段 (`*_ms1_score` / `*_ms1_cos`) 仍照算并写入; 也不影响通过剪枝的肽段的 cosine 算法本身。
```
改为:
```
6. **早过滤**: 若 `light_match_len < 4` 跳过本步 ms2 打分, `*_n_candidates = 0` 且 5 个最佳候选字段全填 `None`。此剪枝不影响通过剪枝的肽段的 cosine 算法本身。
```

- [ ] **Step 9**: 改 line ~320 的 ms1 提及

找:
```
> 排序键选 ms2_cos 的理由: ms1 同位素分布很容易被同区间噪声峰冒充, ms2 b/y 离子匹配的特异性更高, 用它做最终拍板。
```
改为:
```
> 排序键选 ms2_cos 的理由: ms2 b/y 离子匹配的特异性高, 用它做最终拍板。
```

- [ ] **Step 10**: 改配置表 (line ~328-329), 删 abundance_threshold 行

找:
```
| `abundance_threshold` | 0.99 | IsoSpecPy 同位素分布累积概率阈值 (覆盖 99% 信号) |
| `tol_ppm` | 20 | ms1/ms2 m/z 匹配容差 (ppm) |
```
改为:
```
| `tol_ppm` | 20 | ms2 m/z 匹配容差 (ppm) |
```

- [ ] **Step 11**: 改 line ~135 (修改主流程位置引用)

找:
```
(`main.py:multiprocess_row` + `spec_util.py:calc_peptide_isotopic_mass` + `ion_util.py:calc_b_y_ions`)
```
改为:
```
(`main.py:multiprocess_row` + `ion_util.py:calc_b_y_ions`)
```

- [ ] **Step 12**: 改文件末尾的 "代码位置索引" 段 (line ~352-353), 删 ms1 相关条目

找:
```
- `spec_util.py:calc_peptide_isotopic_mass` — 理论同位素分布生成 (按 `include_p_shift` 生成 fullP 或 zeroP)
- `spec_match_util.py:match_isotopic_pattern` — MS1 同位素匹配 + 评分
```
两行整删.

- [ ] **Step 13**: 新增"输入格式"小节 (建议放在第一节 "总体目标" 后面)

在合适位置追加:
```markdown
## 输入格式

谱图源文件: **pFind 转的 MGF (centroided)**, 只含 MS2.

TITLE 例子: `LUMOS2_20230109_XP_DJL_1.47595.47595.2.0.dta`
- 第 1 段 = raw 文件 stem (与 PSM 行 File_Name 同源, 用作 spec_cache key)
- 第 2 段 = scan id (与 PSM 行 File_Name 第 2 段一致)

其它字段:
- `RTINSECONDS` (秒, 内部 / 60 转分钟)
- `CHARGE` (`'2+'`, 取 int)
- `PEPMASS` (`(mz, intensity)`, 取 [0])
```

- [ ] **Step 14**: 最终 grep 复核, 确认无遗漏

```bash
grep -nE 'ms1|abundance_threshold|spec_match_util|isotopic_pattern|calc_peptide_isotopic_mass|mzML|mzml' 重标筛选策略.md
```

**Expected**:
- 空输出, 或者仅余的命中是非问题的 (例如 "ms1" 出现在历史背景描述中, 已明确指出不再使用)
- 如果还有 `21 个字段` / `9 个 fullP_` / `21` 之类的旧数字, 用 edit 改

- [ ] **Step 15**: Commit

```bash
git add 重标筛选策略.md
git commit -m "DOC: 同步重标筛选策略.md 到 ms2-only / MGF

- 字段总数 21 → 17 (删 4 个 ms1 字段)
- 流程图删 ms1 谱图获取 + 拟合步骤
- 删 4.2 节 ms1 同位素峰簇
- 删字段说明 *_ms1_score / *_ms1_cos 两节
- 配置表删 abundance_threshold 行
- 代码位置索引删 ms1 相关条目
- 新增输入格式说明 (MGF + TITLE 解析)
- 所有 mzML 改为 MGF

Co-authored-by: Copilot <223556219+Copilot@users.noreply.github.com>"
```

---

## Task 11: 端到端验证: VFQPSHAGR scan 7462 cosine 回归 (无 commit)

**Goal**: 用 `spec/peaks_*.tsv` 中已导出的 3 个谱图固件 (light 7462 / zeroP 7545 / fullP 7568) 构造一个合成 MGF, 喂给完整 pipeline 跑一行, 验证 `fullP_ms2_cos ≈ 0.957069`, `zeroP_ms2_cos ≈ 0.521626` 与旧 mzml 跑出来的结果一致.

**前置**: VFQPSHAGR 序列, charge=2, modification 空, P 在第 4 位.

- [ ] **Step 1**: 构造合成 MGF 文件 (TITLE 用 pFind 风格, scan id = 7462/7545/7568)

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 << 'EOF'
import pandas as pd

def read_peaks(path):
    df = pd.read_csv(path, sep='\t')
    df = df[df['intensity'] > 0]  # filter 0-intensity profile padding
    return list(zip(df['mz'].tolist(), df['intensity'].tolist()))

specs = {
    7462: ('VFQPSHAGR_light',   2, 0.5, 507.772366, 'spec/peaks_7462.tsv'),
    7545: ('VFQPSHAGR_zeroP',   2, 0.5, 512.804688, 'spec/peaks_7545.tsv'),
    7568: ('VFQPSHAGR_fullP',   2, 0.5, 515.781250, 'spec/peaks_7568.tsv'),
}

out = []
for sid, (label, ch, rt, pepmass, tsv) in specs.items():
    peaks = read_peaks(tsv)
    out.append('BEGIN IONS')
    out.append(f'TITLE=DJL_2.{sid}.{sid}.{ch}.0.dta')
    out.append(f'CHARGE={ch}+')
    out.append(f'RTINSECONDS={rt*60.0}')
    out.append(f'PEPMASS={pepmass}')
    for mz, i in peaks:
        out.append(f'{mz:.6f} {i:.4f}')
    out.append('END IONS')
    out.append('')

with open('spec/DJL_2.mgf', 'w') as f:
    f.write('\n'.join(out))
print('wrote spec/DJL_2.mgf with', len(specs), 'spectra')
EOF
ls -lh spec/DJL_2.mgf
```

> **Engineer Note**: 上面的 pepmass 值是从原 mzml 中读到的近似值 (light=507.77, zeroP=512.80, fullP=515.78). 如果你跑出来 zeroP_n_candidates=0 或 fullP_n_candidates=0, 大概率是这几个数字不精确导致候选窗口过滤掉了; 可以从 `peaks_7545.tsv` 等的注释/列出的 prec_mz 重新校正. 验证目的是 cosine 数字, 不是候选筛选.

- [ ] **Step 2**: 写一个 mini-driver, 模拟 main 主流程对这一条 PSM 跑全套

```bash
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
python3 << 'EOF'
import logging
logging.basicConfig(level=logging.WARNING)

import spec_cache_util, main as m_mod, spec_util, ion_util
import pandas as pd

# 用合成 mgf 建 cache
sc = spec_cache_util.SpectrumCache(['spec/DJL_2.mgf'])
print('loaded specs for stem DJL_2:',
      sorted(sc.ms2scanid_to_spec['DJL_2'].keys()))

# 假装这是从 pFind 拿到的 PSM 行 (轻标 7462)
row = pd.Series({
    'File_Name': 'DJL_2.7462.7462.2.0.dta',
    'Sequence': 'VFQPSHAGR',
    'Charge': 2,
    'Modification': '',   # 空 modification, parse_mods 内部会跳过
    'Label': '1|',
})

# 注册轻标 scan
sc.add_light_ms2_spec(7462, 'DJL_2')

# 修饰组成 map (空 modification 对应空 dict)
mod_map = {}

n_P = row['Sequence'].count('P')
kr = ion_util.silac_add(row['Sequence']) / int(row['Charge'])
zero_shift = kr
full_shift = (ion_util.silac_add(row['Sequence']) + n_P * 6.013813) / int(row['Charge'])

# 给一个超大 RT 窗口, 因为合成数据 RT 都设成了 0.5 (相邻 scan 时间差很小, 不是问题)
target_spec, near_spec = sc.get_spectra_near_scan_id(
    scan_id=7462, file_name='DJL_2',
    min_mz_offset=max(0.0, zero_shift - 10.0),
    max_mz_offset=full_shift + 10.0,
    window=10.0)

print('near specs scan_id =', [s['scan_id'] for s in near_spec])
print('  pepmasses =', [s['pepmass'] for s in near_spec])
print('  target pepmass=', target_spec['pepmass'])

light_spec_array = (target_spec['mz_array'], target_spec['intensity_array'],
                    target_spec['pepmass'])
candidate_array = {s['scan_id']: (s['mz_array'], s['intensity_array'], s['pepmass'])
                   for s in near_spec}

result = m_mod.multiprocess_row(
    row.copy(), mod_map, light_spec_array, candidate_array, tol_ppm=20)

print()
print('=== Result ===')
keys_of_interest = ['abundance', 'strategy', 'light_match_len',
                    'fullP_n_candidates', 'fullP_heavy_spec_id', 'fullP_ms2_cos',
                    'fullP_heavy_match_len', 'fullP_actual_heavy_mz',
                    'fullP_expected_heavy_mz', 'fullP_mz_delta',
                    'zeroP_n_candidates', 'zeroP_heavy_spec_id', 'zeroP_ms2_cos',
                    'zeroP_heavy_match_len', 'zeroP_actual_heavy_mz',
                    'zeroP_expected_heavy_mz', 'zeroP_mz_delta']
for k in keys_of_interest:
    print(f'  {k} = {result.get(k)}')
EOF
```

**Expected** (关键字段):
- `abundance = 1` (序列里 1 个 P)
- `strategy = 'distinct'` (P > 0)
- `light_match_len > 0` (至少几个 b/y 在 light 谱图命中)
- `fullP_n_candidates >= 1`
- `fullP_heavy_spec_id = 7568`
- `fullP_ms2_cos` ≈ 0.957069 (允许 ±0.001 浮点差)
- `zeroP_n_candidates >= 1`
- `zeroP_heavy_spec_id = 7545`
- `zeroP_ms2_cos` ≈ 0.521626 (允许 ±0.001 浮点差)

如果数字偏差较大:
1. 先检查 pepmass 是否在候选窗口内 (前面 print 的 pepmasses)
2. 检查 b/y 离子计算是否正常 (打印 light_theo)
3. 对比 spec/peaks_*.tsv 与 main pipeline 输入 (ms2_match_util.match_ms2_pattern) 看是否在某步丢峰

如果完全跑不通: 大概率有某 task 的代码改漏了, 顺序回看 Task 2-5 的 commit.

- [ ] **Step 3**: (可选, 如果用户已转好 DJL_2.mgf) 跑完整 main.py

```bash
# 临时把 config.ini 改成只跑 file_2, 节省时间
cd /run/media/verden/D/pfind/guangshan/RAW/double_13c/ms1_calc_SILAC
cp config.ini config.ini.bak
# 改 file_num=1, file_1=./../LUMOS2_20230109_XP_DJL_2.mgf
sed -i 's/^file_num = .*/file_num = 1/' config.ini
sed -i 's|^file_1 = .*|file_1 = ./../LUMOS2_20230109_XP_DJL_2.mgf|' config.ini
rm -f checkpoint.pkl SILAC_mix.csv

python3 main.py 2>&1 | tail -20

# 找 VFQPSHAGR scan 7462 那一行
grep -E 'VFQPSHAGR.*7462' SILAC_mix.csv | head -3

# 恢复 config
mv config.ini.bak config.ini
```

**Expected** (CSV 中 VFQPSHAGR scan 7462 那行):
- `fullP_ms2_cos` 列 ≈ 0.957069
- `zeroP_ms2_cos` 列 ≈ 0.521626
- 字段总数 17 + pFind 原始字段 ≈ 与 spec §5 一致

如果用户没转 mgf, 跳过 Step 3, 仅用 Step 2 的合成数据回归; 但要在最终 PR 描述里注明 "全量真实数据回归待用户验证"。

- [ ] **Step 4**: 清理临时文件

```bash
rm -f spec/DJL_2.mgf checkpoint.pkl SILAC_mix.csv
rm -f /run/media/verden/D/pfind/guangshan/RAW/double_13c/*_mgf.cache
```

(不删旧的 mzml `.cache` 因为用户其它项目可能还用)

---

## 完成后的总结 Commit (可选)

如果想加一个总结 commit, 可以新加 docs 文件描述本次重构, 但不是必须的 — 9 个细分 commit 已经覆盖全部改动。

## Self-Review 注意点

**1. Spec 覆盖**:
- spec §1 数据结构 → Task 2 Step 1 完整实现
- spec §2 SpectrumCache 接口 → Task 2 (新增/保留/删除字段全覆盖)
- spec §3 main.py 简化 → Task 3-5
- spec §4 死代码清理 → Task 6-7
- spec §5 CSV 17 列 → 通过 Task 3 字段定义 + Task 11 验证
- spec §6 文档同步 → Task 10
- spec 验证策略 → Task 11

**2. 类型一致性**:
- `scan_id` 全程 int (spec_cache_util 里转换, main 用 `int(ms2id)`)
- `heavy_spec_id` 从 mzml 时代的 `controllerType=0 ... scan=N` 字符串改成 int (大幅简化下游)
- `pepmass` 一律 float
- `rt_min` 一律 float (秒已在 _load_all_mgf 里 / 60)

**3. 调用一致性** (前后任务函数签名对齐):
- T3 后 `multiprocess_row(row, mod_map, light_spec_array, candidate_array, tol_ppm)` 5 参数
- T4 中 `multiprocess_tasks.append(...)` 必须 5 元组与之对齐 ✓
- T4 后 `handle_peptide(pfind_filered_path, mp, sc, cp, rt, mr, tol)` 7 参数
- T5 中 main() 调 handle_peptide 必须 7 参数对齐 ✓
