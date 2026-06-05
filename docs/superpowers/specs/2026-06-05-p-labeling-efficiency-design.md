# P 重标效率拟合工具 — 设计文档

日期: 2026-06-05
状态: Confirmed (开放问题已全部裁定, 待写实施 plan)
依赖项目: 本目录 SILAC pair 流程 (HEAD `a7207e9`)

---

## 一、目标

对 SILAC 实验中已配对的轻/重标 PSM, 拟合每条肽段里**脯氨酸 (P)** 的 ¹³C 重标个数 k,
输出 `p_efficiency = k_best / n_P`.

前提:
- K, R 在重标样品里默认 100% 重标, 不参与拟合
- 只考虑 "K/R 都已重标" 情况下, P 的重标比例
- 样品 P 标记接近双峰 (全标 / 全不标), 故 "单 k 取 cosine 最大" 的简化够用 (见 §九)
- 输入是上游 SILAC pair 工具的 `SILAC_mix.csv`

**本工具是独立下游, 只读上游产物 + PFB, 不修改上游任何代码.**

---

## 二、输入 / 输出

### 数据流 (两段, 互不修改)

```
上游 main.py ──► SILAC_mix.csv ──┐
                                  ├──► p_label_efficiency ──► p_label_efficiency.csv
PFB (../pfb/*.pfb) ──────────────┘
```

`SILAC_mix.csv` 是跑上游 `main.py` 的产物, 本工具运行前需先生成它.
开发/单测阶段用构造样本或真实片段, 不依赖全量跑完.

### 输入
| 文件 | 来源 | 关键字段 |
|---|---|---|
| `SILAC_mix.csv` | 上游 main.py | `File_Name`, `Scan_No` (轻标 MS2), `Exp.MH+`, `Charge`, `Sequence`, `Modification`, `fullP_heavy_spec_id`, `zeroP_heavy_spec_id` |
| `<raw>.pfb` | pXtract3 / pParse2+ | 含 MS1 + MS2; MS2 的 property_str 含 `Precursor Scan` / `Charge` / `monoisotopicMz` |

`File_Name` 形如 `LUMOS2_20230109_XP_DJL_17.55699.55699.3.0.dta`,
第一个 `.` 之前是 raw 名 (→ PFB 文件名 `{raw}.pfb`), `55699` 是轻标 MS2 scan (= `Scan_No`).

### 输出
新 csv (一行一 PSM), 在原 `SILAC_mix.csv` 字段后追加:

| 字段 | 含义 |
|---|---|
| `light_ms1_scan` | 轻标 MS1 母谱 scan (precursor_scan) |
| `heavy_ms1_scan` | 最终采用的重标 MS1 母谱 scan |
| `heavy_source` | 采用了哪套重标 scan (`fullP` / `zeroP`) |
| `light_envelope` | 轻标 M+0..M+5 实测强度 (6 个 float, 分号分隔) |
| `n_P` | 该肽段 P 个数 |
| `cosine_curve` | k=0..n_P 对应的 cosine 值 (n_P+1 个 float, 分号分隔) |
| `k_best` | cosine 最大值对应的 k (并列取较小 k) |
| `p_efficiency` | k_best / n_P (n_P=0 时空) |
| `skip_reason` | 跳过原因, 正常时空 |

---

## 三、核心算法 (用户已确认: cosine + 单 k_best)

### 3.0 常数 (Da)

| 名称 | 值 | 含义 |
|---|---|---|
| `Δm_K` | `6.020132` | K 全重标 (¹³C6) |
| `Δm_R` | `10.008275` | R 全重标 (¹³C6 + ¹⁵N4) |
| `Δm_P_per` | `6.013813` | **每个** P 全重标 (¹³C5 + ¹⁵N1) |
| `NEUTRON` | `1.0033548` | 同位素峰间距 (¹³C−¹²C) |
| `PROTON` | `1.00727646688` | 质子质量 |

> 注: 这三个 SILAC 常数与项目权威定义 (`ion_util.py` / `数值精度说明.md` /
> `重标筛选策略.md`) 完全一致, 保证与上游选 `heavy_spec_id` 时同口径.
> 原 draft 误用 K=8.014199 (K8) / P=5.016774 (¹³C5 only), 已纠正.

### 3.1 提取轻标实测峰簇 (模板)

对每条 PSM:
1. PFB 按 `Scan_No` (轻标 MS2) 定位 → 读 `precursor_scan` → 轻标 MS1 scan.
2. 跳读该 MS1 谱图 → `(mz_array, intensity_array)`.
3. 轻标中性质量与单同位素 m/z (Exp.MH+ 是 [M+H]+):
   ```
   light_neutral = Exp.MH+ - PROTON
   z_light       = Charge
   mono_mz_light = light_neutral / z_light + PROTON
   ```
4. 取 M+0 .. M+5 共 6 个理论 m/z:
   ```
   mz_i_light = mono_mz_light + i * NEUTRON / z_light   (i = 0..5)
   ```
5. 每个 mz_i, 在 MS1 谱图 ±tol_ppm 内取**最近**理论 m/z 的峰 → intensity (无峰填 0).
6. 得轻标 envelope `v_light = [I0..I5]`.

**Sanity check** (任一不满足则 skip):
- 轻标 MS1 scan 找到且 `precursor_scan ∉ {0, None}` (否则 `light_precursor_zero`)
- v_light 不全 0 (`light_envelope_empty`)
- v_light[0] > 0 (`light_mono_missing`)

### 3.2 重标谱定位 (两套都跑)

对 `fullP_heavy_spec_id` 与 `zeroP_heavy_spec_id` **各跑一遍** (存在的那些):
1. PFB 按该 spec_id 定位 MS2 → 读 `precursor_scan` (重标 MS1 scan) 与 **MS2 自身 `Charge` = z_heavy**.
2. `precursor_scan ∈ {0, None}` → 该套记 `heavy_precursor_zero`, 跳过这套.
3. 跳读重标 MS1 → `(mz_array, intensity_array)`.

两套都缺 (或都跳过) → 整条 PSM skip (`heavy_ms2_not_found` / `heavy_ms1_not_found`).
`heavy_spec_id == Scan_No` (自比) → 该套跳过 (`self_scan_conflict`).

### 3.3 枚举 k 平移 + 取实测向量

`n_P = Sequence.count('P')`. 对每个 k ∈ {0,...,n_P}:
```
Δm_total(k)     = N_K * Δm_K + N_R * Δm_R + k * Δm_P_per
heavy_neutral(k)= light_neutral + Δm_total(k)
heavy_mono_mz(k)= heavy_neutral(k) / z_heavy + PROTON
mz_i_heavy(k)   = heavy_mono_mz(k) + i * NEUTRON / z_heavy   (i = 0..5)
```
> 用中性质量 + Δm 再除 z_heavy (而非平移轻标 m/z), 以正确支持 z_heavy ≠ z_light 的跨电荷 pair.

在重标 MS1 ±tol_ppm 内每个 `mz_i_heavy(k)` 取最近峰 → `v_heavy_obs(k) = [I0'..I5']`.

### 3.4 Cosine + 选 k

```
cos(k) = dot(v_light, v_heavy_obs(k)) / (||v_light|| * ||v_heavy_obs(k)||)
```
(任一向量模长 0 → cos(k) = 0)

每套 (fullP / zeroP) 得到:
- `cosine_curve = [cos(0)..cos(n_P)]`
- `k_best = argmax cos(k)` (**并列取较小 k**, numpy argmax 默认行为)
- `p_efficiency = k_best / n_P`

### 3.5 fullP vs zeroP 选择

两套各自算出 cosine_curve. **取 `max(cosine_curve)` 更高的那套**作为最终输出,
并记录 `heavy_source` 与对应 `heavy_ms1_scan`. 只有一套可用时直接用那套.

### 3.6 n_P = 0

序列无 P → 无 k 可拟合. skip 拟合, `skip_reason = n_P_zero`, `p_efficiency` 留空,
输出行保留 (其余可填字段照填).

---

## 四、模块划分

```
ms1_calc_SILAC/p_label_efficiency/
├── __init__.py
├── pfb_reader.py         # PFB 解析 (header / footer addr_list / 跳读单个 spectrum)
├── envelope.py           # 提取 M+0..M+5 实测峰簇 (mz 容差 + 最近峰)
├── shift_calc.py         # Δm 常数 + Δm_total(k)
├── fit.py                # 主循环: 对每条 PSM 算 cosine 曲线 + 选 k_best + 选 fullP/zeroP
├── main.py               # CLI 入口: 读 csv → 跑 fit → 写 csv
└── config.ini            # 输入 csv 路径 / PFB 目录 / 容差 / 输出路径
```

每个模块 < 150 行, 单一职责.

### 4.1 pfb_reader.py 接口

```python
class PfbReader:
    def __init__(self, path: str):
        # 启动一次性读 footer addr_list; 断言 len(addr_list) == Scan_Num.
        ...
    def get_spectrum(self, scan_no: int) -> Spectrum:
        # f.seek(addr_list[scan_no-1]) 跳读;
        # 读完校验解析出的 property Scan 字段 == scan_no, 不符则改建 {scan->addr} 映射.
        ...

@dataclass
class Spectrum:
    scan_no: int
    ms_level: int                    # 1 or 2
    rt: float
    mz_array: np.ndarray             # float64
    intensity_array: np.ndarray      # float64 (PFB 中为 double, 启动期对真实文件校验)
    precursor_scan: Optional[int]    # MS2 only
    monoisotopic_mz: Optional[float] # MS2 only
    charge: Optional[int]            # MS2 only
```

property_str token 顺序 (按 `docs/PFB.md`):
`Scan, MsType, RT, InstrumentType[, Charge, MH+, IonInjTime, ActCenter, ActType, PrecursorScan, ActWindow, NCE, monoisotopicMz]`
(方括号内仅 MS2). 解析按 `\t` split.

### 4.2 envelope.py 接口

```python
def extract_envelope(
    spectrum: Spectrum,
    mz_centers: list[float],   # 6 个理论 m/z
    tol_ppm: float = 20.0,
) -> np.ndarray:                # shape=(6,), float64
    """每个 mz 在 ±tol_ppm 内取最近理论 m/z 的峰强度, 无峰填 0."""
```

### 4.3 fit.py 接口

```python
def fit_psm(
    psm_row: dict,
    pfb_reader: PfbReader,
    n_envelope: int = 6,
    tol_ppm: float = 20.0,
) -> FitResult:
    """返回 light_ms1_scan / heavy_ms1_scan / heavy_source /
    light_envelope / n_P / cosine_curve / k_best / p_efficiency / skip_reason."""
```

---

## 五、数据流 (单条 PSM)

```
SILAC_mix.csv 行
    ↓ File_Name → raw → {raw}.pfb
PfbReader.get_spectrum(Scan_No) → precursor_scan (+guard ≠0)
    ↓
PfbReader.get_spectrum(precursor_scan) → light MS1
    ↓ mono_mz_light + extract_envelope() → v_light  (sanity check)
for hid in [fullP_heavy_spec_id, zeroP_heavy_spec_id] (存在的):
    get_spectrum(hid) → precursor_scan_heavy (+guard ≠0) + z_heavy
    get_spectrum(precursor_scan_heavy) → heavy MS1
    for k in 0..n_P: shift → mz_centers_heavy(k) → extract_envelope → v_heavy(k)
    cosine_curve = [cos(v_light, v_heavy(k))]
    ↓
取 max(cosine_curve) 更高的一套 → k_best (并列取小) → p_efficiency = k_best/n_P
    ↓
写一行到输出 csv
```

---

## 六、错误处理 / 跳过条件

| skip_reason | 触发 |
|---|---|
| `light_ms2_not_found` | PFB 查不到 Scan_No |
| `light_precursor_zero` | 轻标 MS2 的 precursor_scan ∈ {0, None} |
| `light_ms1_not_found` | 轻标 precursor_scan 在 PFB 查不到 |
| `light_envelope_empty` | v_light 全 0 |
| `light_mono_missing` | v_light[0] = 0 |
| `heavy_ms2_not_found` | 两套重标 MS2 scan 都查不到 |
| `heavy_precursor_zero` | 重标 MS2 precursor_scan ∈ {0, None} (单套级, 两套都此则整条跳) |
| `heavy_ms1_not_found` | 重标 precursor_scan 查不到 |
| `self_scan_conflict` | heavy_spec_id == Scan_No (单套级) |
| `n_P_zero` | 序列无 P |

所有跳过 PSM 保留输出行 (可填字段照填 + skip_reason 填值), 方便统计.

---

## 七、参数 (config.ini)

```ini
[input]
silac_csv = ../SILAC_mix.csv

[pfb]
dir = ../pfb/
filename_pattern = {raw}.pfb           ; raw 来自 File_Name 第一个 '.' 前的段

[envelope]
n_peaks = 6                            ; M+0 .. M+5
tol_ppm = 20.0                         ; 可下调到 ~10 减少干扰
charge_from_psm = true                 ; 轻标用 csv Charge; 重标用 MS2 自身 Charge

[output]
outfile = p_label_efficiency.csv
```

---

## 八、测试策略

1. **PFB reader 单元测试** — 构造/取一个已知 scan 的小 PFB, 验证 mz/intensity 正确;
   验证 `addr_list[scan-1]` 索引 (读后断言 Scan 字段一致); 验证 intensity 字宽 (double).
2. **envelope 提取测试** — 构造假谱 (mz=400, 400.5, 401), 验证 ±tol_ppm 取最近峰 + 无峰填 0.
3. **shift_calc 测试** — N_K=1, N_R=0, k=2, z_heavy=2, 验证 mz 偏移到小数后 6 位.
4. **precursor_scan=0 守卫测试** — 构造 precursor_scan=0 的 MS2, 验证走 skip 不 seek scan 0.
5. **端到端测试** — 真实 SILAC_mix.csv 1 条 PSM, 跑通输出.
6. **手动 sanity** — 找已知近 100% 重标的 PSM, 看 cosine_curve 是否 k=n_P 时最大.

---

## 九、不在本次范围 (YAGNI)

- 不算理论同位素分布 (用轻标实测平移代替)
- 不做 RT 窗口内多张 MS1 平均 (precursor_scan 唯一一张)
- 不做 binomial 混合模型 / 丰度加权 (用户明确: 单 k 直接取 cosine 最大)
  - 已知局限: P 部分标记 (混合态) 时 cosine 对每个被占据的 k 都≈1, k_best 偏向众数且受噪声影响;
    样品近双峰时可接受. 后期若需真实效率再引入丰度估计.
- 不处理 K/R 部分重标 (假设 100%)
- 不输出 PNG 拟合曲线 (后期需要再加)

---

## 十、开放问题裁定结果

1. **重标 scan_id**: 两套都跑, 取 cosine 峰值更高者 (§3.5). ✅
2. **PFB 路径/命名**: `{raw}.pfb`, 目录 config 配置 (默认 `../pfb/`). ✅
3. **k_best 并列**: 取较小 k. ✅
4. **n_P=0**: 跳过拟合, skip_reason=n_P_zero, 保留行. ✅
5. **质量常数**: 按项目权威 K=6.020132 / R=10.008275 / P=6.013813. ✅
6. **电荷**: 轻标用 PSM Charge, 重标用重标 MS2 自身 Charge. ✅

---

## 十一、实施次序 (写 plan 时细化)

阶段 1: pfb_reader + envelope + 单元测试 (含索引/字宽/precursor=0 守卫)
阶段 2: shift_calc + fit (cosine + 选 k + 选 fullP/zeroP)
阶段 3: main + config + 端到端
阶段 4: 先跑上游产出 SILAC_mix.csv, 再真实数据跑通 + 人工抽查
