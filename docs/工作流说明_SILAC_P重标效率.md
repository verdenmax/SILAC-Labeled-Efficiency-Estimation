# SILAC 双标 → P 重标效率 工作流说明

本文档描述本目录 (`ms1_calc_SILAC/`) 两段式工作流的全貌: 从 pFind 鉴定结果出发,
先配对轻/重标 PSM, 再拟合每条肽段中脯氨酸 (P) 的 ¹³C 重标效率.

适用读者: 接手本流程、需要从头跑一遍或维护代码的人.

---

## 一、整体数据流

```
质谱原始数据 (.raw)
   │  pParse / pXtract3
   ├──────────────► .mgf  (MS2 谱图, 上游配对用)
   └──────────────► .pfb  (MS1 + MS2, 含 precursor_scan, 下游拟合用)
        │
pFind 鉴定 ──► pFind.spectra (PSM 列表, 含 Label 轻/重标)
        │
        ▼
┌─────────────────────────────────────────────────────────┐
│ 第 1 段: SILAC pair  (上游, 现有 main.py + *_util.py)     │
│   输入: pFind.spectra + .mgf                              │
│   输出: SILAC_mix.csv                                     │
│         (每条轻标 PSM 追加 fullP_* / zeroP_* 重标谱字段)  │
└─────────────────────────────────────────────────────────┘
        │  SILAC_mix.csv
        ▼
┌─────────────────────────────────────────────────────────┐
│ 第 2 段: P 重标效率  (下游, 新 p_label_efficiency/ 包)    │
│   输入: SILAC_mix.csv + .pfb                              │
│   输出: p_label_efficiency.csv                            │
│         (每条 PSM 追加 cosine_curve / k_best /            │
│          p_efficiency / skip_reason 等)                   │
└─────────────────────────────────────────────────────────┘
```

两段**互不修改**: 下游只读上游产物, 不改上游代码.

---

## 二、第 1 段: SILAC pair (上游, 已有)

**目的**: 对每条轻标 PSM, 在同一 MGF 内找到它对应的重标谱图.

**关键点**:
- 只处理轻标 PSM (`Label` 含 `1|`).
- 对每条 PSM 同时跑两套假设:
  - **fullP**: 该肽段所有 P 都带 SILAC ¹³C 重标
  - **zeroP**: 所有 P 都不带
- 在 neutral mass (Da) 空间开候选窗口, 比理论 heavy b/y 与候选谱图的 MS2 cosine,
  各取最佳候选 → 输出 `fullP_heavy_spec_id` / `zeroP_heavy_spec_id` 等字段.
- `strategy` 字段: `distinct` (P>0, 两策略不同) / `shared` (P=0, 两策略等价).

**运行**:
```bash
make run          # 即 python3 main.py
# 或
python3 main.py --configpath ./config.ini
```
配置见 `config.ini` ([raw] 列 MGF 文件; [config] pFind.spectra 路径 / 输出 / 容差).

详见 `重标筛选策略.md` (策略细节) 与 `数值精度说明.md` (质量常数精度).

---

## 三、第 2 段: P 重标效率拟合 (下游, 本次新增)

**目的**: 对已配对的每条 PSM, 拟合肽段中**有几个 P 被 ¹³C 重标** (k), 输出
`p_efficiency = k_best / n_P`. K / R 默认 100% 重标, 不参与拟合.

### 3.1 算法 (单条 PSM)

1. **轻标模板**: 用 `Scan_No` 在 PFB 定位轻标 MS2 → 读 `precursor_scan` → 轻标 MS1.
   按单同位素 m/z 取 M+0..M+5 实测峰强度 → 模板向量 `v_light`.
2. **重标枚举**: 对 `fullP_heavy_spec_id` 与 `zeroP_heavy_spec_id` 各跑一套.
   读重标 MS2 → `precursor_scan` + 自身电荷 → 重标 MS1.
   对 k = 0..n_P, 按质量平移 `Δm(k) = N_K·ΔK + N_R·ΔR + k·ΔP` 算重标 M+0..M+5 位置,
   取实测峰 → `v_heavy(k)`.
3. **打分选 k**: `cos(k) = cosine(v_light, v_heavy(k))`;
   `k_best = argmax`(并列取较小 k); `p_efficiency = k_best / n_P`.
4. **选源**: fullP / zeroP 两套取 `max(cosine)` 更高者输出.

### 3.2 质量常数 (与上游一致, K6 / R10 / P 每个 ¹³C5¹⁵N1)

| 常数 | 值 (Da) |
|---|---|
| Δm_K | 6.020132 |
| Δm_R | 10.008275 |
| Δm_P (每个) | 6.013813 |
| 同位素峰间距 | 1.0033548 |
| 质子 | 1.00727646688 |

### 3.3 跳过条件 (skip_reason)

正常时为空; 否则取以下之一, 输出行保留便于统计:

`light_ms2_not_found` · `light_precursor_zero` · `light_ms1_not_found` ·
`light_envelope_empty` · `light_mono_missing` · `heavy_ms2_not_found` ·
`heavy_precursor_zero` · `heavy_ms1_not_found` · `self_scan_conflict` ·
`heavy_low_ms2_cos` (两套上游 ms2_cos 均低于阈值) ·
`n_P_zero` · `pfb_not_found` (整张 PFB 缺) · `pfb_open_error` (PFB 损坏/字宽错配) ·
`fit_error` (单行异常, 不中止整批)

### 3.4 输出列 (追加在 SILAC_mix.csv 字段后)

`light_ms1_scan` · `heavy_ms1_scan` · `heavy_source` (fullP/zeroP) ·
`light_envelope` · `n_P` · `cosine_curve` · `k_best` · `p_efficiency` · `skip_reason`

### 3.5 运行

```bash
make plabel        # 即 python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini
make test-plabel   # 跑单元测试 (43 passed)
```

**并行**: 按 raw (PFB 文件) 分组多进程, 每个进程处理一个 `.pfb` 的全部行
(各自开一次 PfbReader, 文件句柄不跨进程). 输出按原始行序重组, 与单进程结果一致.
进程数默认 `min(CPU核数, raw数)`, 可用 `[run] processes` 覆盖 (设 1 走单进程便于调试).
提示: 让输入 csv 大致按 `File_Name` 排列, 同一 raw 的行落在同一进程, 减少重复建索引.

**运行结束统计报告**: plabel 跑完会在终端打印并写出 `<outfile>.summary.txt`, 含:
成功有效条数; 成功行 `p_efficiency` 的 count/mean/median/std/min/P25/P75/max;
以及各 `skip_reason` 的计数与占比 (按计数降序). 用来一眼体检结果质量.

配置见 `p_label_efficiency/config.ini`:
- `[input] silac_csv` — 上游产物路径
- `[pfb] dir` / `filename_pattern` — PFB 目录与命名 (默认 `{raw}.pfb`)
- `[pfb] intensity_dtype` — `d`(double, 默认) / `f`(float); 见下方注意事项
- `[envelope] tol_ppm` — 取峰容差 (默认 20, 可下调减少干扰)
- `[run] processes` — 进程数, `0`=自动 `min(CPU核数, raw数)`
- `[filter] min_ms2_cos` — 上游质量门: fullP/zeroP 的上游 `ms2_cos` 低于此值的源不参与
  下游选择; 两套都不达标则 `skip_reason=heavy_low_ms2_cos`; `0`=不过滤 (默认)

### 3.6 选 min_ms2_cos 阈值 (数据驱动)

阈值不要拍脑袋. 先用 `min_ms2_cos=0` 跑 (或直接分析上游 csv), 再看分布定阈值:

```bash
make ms2cos-stats   # 即 python3 -m p_label_efficiency.ms2cos_stats --configpath ...
```

输出每行 `max(fullP_ms2_cos, zeroP_ms2_cos)` 的分位数、文本直方图、各候选阈值下的
PSM 存活率, 并按直方图谷底给出**起步阈值建议**. 真实/假配对通常呈双峰, 阈值取谷底;
分布若非双峰, 直接按存活率与目标纯度权衡. 经验区间多在 0.5~0.7.

---

## 四、上线前必做的人工校验

下游依赖真实 PFB, 首次跑前请按 `docs/superpowers/plans/2026-06-05-p-labeling-efficiency.md`
Task 8 抽查:

1. **intensity 字宽**: `docs/PFB.md` 写/读范例对 intensity 字宽 (float vs double)
   描述不一致. PfbReader 默认 `d` 并在启动期自校验 (首张谱结束偏移须对齐); 若报
   "intensity 字宽校验失败", 把 `config.ini` 的 `intensity_dtype` 改成 `f` 重试.
2. **scan 索引**: PfbReader 用每张谱 property 的 Scan 字段建 `{scan→addr}` 映射,
   不假设 `scan == index+1`. 抽查 `get_spectrum(已知scan).scan_no` 是否一致.
3. **Exp.MH+ 语义**: 确认 `Exp.MH+` 是轻标 (未标记) 质量, 且 `Modification` 未把
   SILAC 标记算进去, 否则会重复计质量平移 (`light_neutral = Exp.MH+ - 质子`).
4. **效率合理性**: 找已知近 100% 重标的 PSM, 看 `cosine_curve` 是否在 k=n_P 处最大.

---

## 五、方法学局限 (重要)

下游用 **cosine + 单 k_best** 的简化方案. 当 P 标记接近**双峰** (全标 / 全不标) 时够用.
但若样品 P 是**部分标记的混合态** (一群分子标 0 个、一群标 1 个…), 由于每多标 1 个 P
重标簇整体上移约 6 个同位素位置, 各 k 簇形状都≈模板, cosine 对每个被占据的 k 都≈1,
`k_best` 会偏向众数且受噪声影响——此时 `p_efficiency` 不代表真实平均效率.
后期若需真实效率, 应改用各 k 簇的**丰度加权** (`Σ k·w_k / (n_P·Σ w_k)`) 或 binomial 拟合.

---

## 六、文件索引

| 文件 / 目录 | 说明 |
|---|---|
| `main.py` + `*_util.py` | 第 1 段 SILAC pair (上游) |
| `重标筛选策略.md` / `数值精度说明.md` | 上游策略与精度文档 |
| `p_label_efficiency/` | 第 2 段 P 重标效率 (下游包) |
| `docs/PFB.md` | PFB / PF 二进制格式说明 |
| `docs/superpowers/specs/2026-06-05-p-labeling-efficiency-design.md` | 下游设计文档 |
| `docs/superpowers/plans/2026-06-05-p-labeling-efficiency.md` | 下游实施计划 (含 Task 8 人工校验) |
| 本文档 | 工作流总览 |
