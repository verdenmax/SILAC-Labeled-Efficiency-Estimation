# p_label_efficiency — P 重标效率拟合

独立下游工具: 读上游 `SILAC_mix.csv` + PFB 谱图, 对每条 PSM 拟合脯氨酸 P 的
¹³C 重标个数 k, 输出 `p_efficiency = k_best / n_P`.

设计: `docs/superpowers/specs/2026-06-05-p-labeling-efficiency-design.md`

## 运行

1. 先用上游 `main.py` 生成 `SILAC_mix.csv`.
2. 准备 PFB: 每个 raw 一个 `{raw}.pfb`, 放在 `config.ini` 的 `[pfb] dir`.
3. 跑:

       python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini

按 raw 分组多进程并行; 进程数默认 `min(CPU核数, raw数)`, 可用 `config.ini`
的 `[run] processes` 覆盖 (设 1 走单进程便于调试).

## 测试

    python3 -m pytest p_label_efficiency/tests/ -v

## 输出列 (追加在原 csv 后)

light_ms1_scan, heavy_ms1_scan, heavy_source, light_envelope, n_P,
cosine_curve, k_best, p_efficiency, skip_reason
