# MGF 输入 + ms2-only 重构 设计文档

**日期**: 2026-05-30
**主题**: 把输入格式从 mzML 改为 pFind 转出的 MGF, 同时彻底删除 ms1 相关代码
**背景**: 项目已简化为 fullP / zeroP 双策略, 不再枚举 P 重标丰度, ms1 同位素拟合
失去意义。继续保留 ms1 相关字段与代码会误导后续维护, 并阻挡输入格式切换。

## 目标

1. 改读 pFind 转的 MGF 文件 (centroided, 只含 MS2), 不再支持 mzML
2. 删干净所有 ms1 计算路径 (`spec_match_util.match_isotopic_pattern`,
   `spec_util.calc_peptide_isotopic_mass`, ms1 谱图加载, MS2→MS1 映射等)
3. 输出 CSV 减少到 17 列 (删 4 个 ms1_* 字段)
4. 保持 ms2 计算逻辑 (`ion_util.calc_b_y_ions`, `ms2_match_util.match_ms2_pattern`,
   候选窗口逻辑) 与现有完全一致, 仅切换数据源

## 非目标

- 不抽象统一 reader 接口 (放弃方案 B 的双 reader 设计)
- 不恢复任何 ms1 特征
- 不动 `ion_util.py` / `ms2_match_util.py` / `重标筛选策略.md` 的核心算法描述

## 输入数据格式

pFind 转的 MGF 示例:

```
BEGIN IONS
TITLE=LUMOS2_20230109_XP_DJL_1.3.3.3.dta
CHARGE=3+
RTINSECONDS=0.477099
PEPMASS=532.8543091
141.66779 4661.9
...
END IONS
```

关键字段解析:
- `TITLE` 第 1 段 = raw 文件名 stem (`LUMOS2_20230109_XP_DJL_1`)
- 用正则 `^(.+?)\.(\d+)\.(\d+)\.(\d+)` 匹配 TITLE
  - group(1) = stem
  - group(2) = scan_first ← 即 scan id
  - group(3) = scan_last
  - group(4) = charge
  - 与 PSM 行 `File_Name` (`LUMOS2_..._1.47595.47595.2.0.dta`) 同源, scan id 一致
  - 兼容 pFind 简洁 TITLE (`...dta` 结尾) 与 msconvert 默认 TITLE (后续带 ` File:...`)
- `RTINSECONDS` 单位是 **秒**, 需 `/ 60` 转分钟 (与原 mzml `scan start time` 单位一致)
- `CHARGE=3+` → pyteomics 解析为 `ChargeList([3])`, 取 `int(params['charge'][0])`
- `PEPMASS` → `params['pepmass']` 是 `(mz, intensity)` 元组, 取 `[0]`
- MGF 本身**不含 MS1 谱图**, 也无 MS2→MS1 映射

## 设计

### §1 数据结构 — 扁平 dict

`spec_cache_util.SpectrumCache` 内部存储改为扁平 dict, 不再用 pyteomics 嵌套结构:

```python
spec = {
    'scan_id': int,            # 正则取 TITLE 第 2 段 (group(2))
    'title': str,              # 整个 TITLE, 当日志用
    'mz_array': list[float],
    'intensity_array': list[float],
    'rt_min': float,           # = RTINSECONDS / 60
    'pepmass': float,          # = params['pepmass'][0]
    'charge': int,             # = int(params['charge'][0])
}
```

### §2 SpectrumCache 接口变更

**保留** (签名不变, 内部用新字段):
- `__init__(all_spec_file)` — 接受 `.mgf` 路径列表
- `get_ms2_spec(scan_id, file_name)` — 返回扁平 dict
- `add_light_ms2_spec(scan_id, file_name)`
- `get_spectra_near_scan_id(scan_id, file_name, min_mz_offset, max_mz_offset, window=0.4)`
  - 内部用 `spec['rt_min']` / `spec['pepmass']` / `spec['charge']`
  - `window` 单位仍是分钟 (rt_min 已转换), 上游调用方无需感知

**删除**:
- `get_ms1spectrum_by_ms2scan_id()` — 不再需要 MS1 映射
- `_extract_scan_number()` (mzml regex) → 替换为 `_extract_scan_from_title()`
- `_load_all_spectra()` 内的 MS1 分支 (`if spec['ms level']==1` 整段)
- 字段 `ms1scanid_to_spec`, `ms2id_to_ms1id`
- `add_spec()`, `save_result()`, `_save_spec()` — main.py 已注释掉调用, 死代码

**新增**:
- `_load_all_mgf(mgf_file)` — 用 `pyteomics.mgf.read()` 遍历, 返回 `dict[int, spec_dict]`
- `_extract_scan_from_title(title)`

**缓存**: 改名 `../{hash}_mgf.cache`, 与旧 mzml cache 互不冲突。

### §3 main.py 变更

**multiprocess_row 签名简化** (删 4 个 ms1 参数):

```python
def multiprocess_row(row, modification_map,
                     light_spec_array, candidate_array, tol_ppm):
```

**_score_strategy 简化**: 删 ms1 拟合段 (line 84-93), 返回 dict 删 `ms1_score` / `ms1_cos`
**_empty_strategy_block**: 同删 2 个 None 字段

**handle_peptide 简化**:
- 删 `modification_composition` 计算 (line 282-283)
- 删 ms1 谱图获取 (line 293-303)
- 删 `mz_array = spec['m/z array']` (line 306-307, 是 ms1)
- `light_spec_array` 改用扁平 dict:
  ```python
  light_spec_array = (target_spec['mz_array'],
                      target_spec['intensity_array'],
                      target_spec['pepmass'])
  ```
- `candidate_array` 同改, key 用 `spec['scan_id']` (int):
  ```python
  for spec in near_spec:
      candidate_array[spec['scan_id']] = (
          spec['mz_array'], spec['intensity_array'], spec['pepmass'])
  ```

**配置 / argparse**: 砍 `abundance_threshold` (config.ini / argparse / 函数签名)

### §4 死代码清理

| 文件 / 函数 | 处理 |
|---|---|
| `spec_match_util.py` | **整文件删** (7 个函数全是 ms1 辅助, 主流程只用 `match_isotopic_pattern`, 其它 6 个全无依赖) |
| `spec_util.calc_peptide_isotopic_mass` | 删 |
| `spec_util.filter_label_light` | 保留 |
| `spec_util.pFind_Filtered_FileName_to_scanid_filename` | 保留 |
| `spec_util.check_modify` / `modification_to_compositon` / `modification_to_compositon_map` | 保留 (b/y 离子用) |
| `dump_spec.py` | 升级到 MGF 版本 (`pyteomics.mgf.read` + TITLE scan id 解析) |
| `temp.py` | 不动 |

### §5 输出 CSV 字段 (17 列 = 3 共享 + 7 fullP + 7 zeroP)

| 共享 (3) | fullP_ / zeroP_ 各 7 |
|---|---|
| abundance | n_candidates |
| strategy | expected_heavy_mz |
| light_match_len | ms2_cos |
|  | heavy_match_len |
|  | heavy_spec_id |
|  | actual_heavy_mz |
|  | mz_delta |

**删除**: `fullP_ms1_score`, `fullP_ms1_cos`, `zeroP_ms1_score`, `zeroP_ms1_cos`

**`heavy_spec_id` 值类型变化**:
- 旧: 字符串 `"controllerType=0 controllerNumber=1 scan=7568"`
- 新: int `7568` (直接用 scan_id)
- 下游若解析此字段需简化逻辑 (本项目无下游脚本依赖)

### §6 文档同步 (重标筛选策略.md)

- 第 1 节流程图: 删 ms1 拟合步骤
- 第 2 节配置: 删 `abundance_threshold` 项
- 第 5 节字段说明: 删 ms1_score / ms1_cos
- 全文 grep `ms1` `mzML` `mzml` 检查每处描述
- 新增章节 "输入格式": pFind 转 MGF (centroided), TITLE 第 2 段 = scan id

## 验证策略

1. **回归测试**: 用一条已跑过的 PSM (例 VFQPSHAGR scan 7462)
   - 旧实现: fullP_ms2_cos = 0.957069, zeroP_ms2_cos = 0.521626
   - 新实现预期: 数字应当**完全一致** (算法不变, 仅切数据源)
   - 若不一致: 大概率 MGF vs mzML 谱图数据有差 (pFind 转换可能有 noise removal), 报告差异但不算 bug
2. **小子集冒烟**: 一个 raw 文件 (~100-1000 条 PSM) 跑通确认整体不崩

## Git Commit 计划

- `REFACTOR: 删除 ms1 相关代码, 简化 SpectrumCache 数据结构`
- `FEAT: 改用 MGF 输入, 适配 pFind dta TITLE 格式`
- `DOC: 同步重标筛选策略.md 到 ms2-only / mgf`

## 风险与缓解

| 风险 | 缓解 |
|---|---|
| 旧 mzml cache 被误读 | 新 cache 用 `_mgf.cache` 后缀区分 |
| RT 单位错 (秒/分混淆) | 加载时立刻 `/60` 转分钟, 单一职责 |
| 序列没 K/R 时 charge=0 等异常 | pyteomics ChargeList 可能为空, fallback 默认 1 |
| pFind MGF 没有 PEPMASS 或 CHARGE | 应当不会, 若有日志警告并跳过 |
| 候选窗口因 MS2 precursor 精度低于 MS1 而偏 | 现有算法 ±10 Da 窗口足够宽, 无需改动 |
