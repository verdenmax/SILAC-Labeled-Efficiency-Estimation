"""分析 SILAC_mix.csv 里上游 ms2_cos 分布, 辅助选择 [filter] min_ms2_cos 阈值.

用法:
    python3 -m p_label_efficiency.ms2cos_stats --silac_csv SILAC_mix.csv
    python3 -m p_label_efficiency.ms2cos_stats --configpath p_label_efficiency/config.ini

每行取 max(fullP_ms2_cos, zeroP_ms2_cos) 作为"该 PSM 的最佳重标证据强度"
(质量门按各源独立判, 但至少一套存活才会进下游选择, 故用 max 看存活率).
"""
import argparse
import configparser

import numpy as np
import pandas as pd

SURVIVAL_THRESHOLDS = [0.3, 0.4, 0.5, 0.6, 0.7]
PERCENTILES = [0, 5, 10, 25, 50, 75, 90, 95, 100]
N_BINS = 20


def _combined_max(df):
    """每行 max(fullP_ms2_cos, zeroP_ms2_cos), 两套全空 → NaN."""
    cols = [c for c in ('fullP_ms2_cos', 'zeroP_ms2_cos') if c in df.columns]
    if not cols:
        return pd.Series([np.nan] * len(df), dtype=float)
    sub = df[cols].apply(pd.to_numeric, errors='coerce')
    return sub.max(axis=1, skipna=True)


def analyze(df):
    """返回 ms2_cos 分布统计 dict.

    keys: n_rows, n_valid, percentiles(list[(p,val)]),
          survival(list[(t,frac)]), histogram(list[(lo,hi,count)]),
          suggested_threshold(float|None)
    """
    n_rows = len(df)
    combined = _combined_max(df)
    valid = combined.dropna().to_numpy(dtype=float)
    n_valid = int(valid.size)

    if n_valid == 0:
        return {
            'n_rows': n_rows, 'n_valid': 0,
            'percentiles': [(p, None) for p in PERCENTILES],
            'survival': [(t, None) for t in SURVIVAL_THRESHOLDS],
            'histogram': [], 'suggested_threshold': None,
        }

    percentiles = [(p, float(np.percentile(valid, p))) for p in PERCENTILES]
    survival = [(t, float(np.mean(valid >= t))) for t in SURVIVAL_THRESHOLDS]

    counts, edges = np.histogram(valid, bins=N_BINS, range=(0.0, 1.0))
    histogram = [(float(edges[i]), float(edges[i + 1]), int(counts[i]))
                 for i in range(N_BINS)]

    suggested = _valley_threshold(counts, edges)

    return {
        'n_rows': n_rows, 'n_valid': n_valid,
        'percentiles': percentiles, 'survival': survival,
        'histogram': histogram, 'suggested_threshold': suggested,
    }


def _valley_threshold(counts, edges, lo=0.2, hi=0.8):
    """启发式: 取 [lo,hi] 内"最小计数连续区间"的中点作为谷底.

    比"第一个最小 bin"更稳: 双峰间的空隙取正中, 而非贴着某一峰边缘.
    仅作起步参考; 分布若非双峰则意义有限.
    """
    centers = (edges[:-1] + edges[1:]) / 2.0
    mask = (centers >= lo) & (centers <= hi)
    if not np.any(mask):
        return float(np.median(centers))
    idxs = np.where(mask)[0]
    sub = counts[idxs]
    is_min = sub == sub.min()

    best_len, best_mid_local = 0, len(idxs) // 2
    run_start = None
    for j in range(len(is_min) + 1):
        if j < len(is_min) and is_min[j]:
            if run_start is None:
                run_start = j
        elif run_start is not None:
            run_len = j - run_start
            if run_len > best_len:
                best_len = run_len
                best_mid_local = (run_start + j - 1) // 2
            run_start = None
    return float(round(centers[idxs[best_mid_local]], 3))


def _text_histogram(histogram, width=50):
    if not histogram:
        return "  (无有效数据)"
    max_c = max(c for _, _, c in histogram) or 1
    lines = []
    for lo, hi, c in histogram:
        bar = '#' * int(round(c / max_c * width))
        lines.append(f"  {lo:.2f}-{hi:.2f} | {bar} ({c})")
    return '\n'.join(lines)


def format_report(res):
    lines = []
    lines.append("=== ms2_cos 分布分析 ===")
    lines.append(f"总行数: {res['n_rows']}; "
                 f"有效 (至少一套 ms2_cos 非空): {res['n_valid']}")
    if res['n_valid'] == 0:
        lines.append("无有效 ms2_cos 数据 (检查 SILAC_mix.csv 是否含 "
                     "fullP_ms2_cos / zeroP_ms2_cos 列).")
        return '\n'.join(lines)

    lines.append("\n分位数 (每行取 max(fullP, zeroP)):")
    lines.append("  " + "  ".join(f"P{p}={v:.3f}"
                                   for p, v in res['percentiles']))

    lines.append("\n各阈值下 '至少一套存活' 的 PSM 占比:")
    for t, frac in res['survival']:
        kept = int(round(frac * res['n_valid']))
        lines.append(f"  min_ms2_cos={t:.1f} → {frac*100:5.1f}% "
                     f"(留 {kept} / {res['n_valid']})")

    lines.append("\n文本直方图 (0..1, 20 bins):")
    lines.append(_text_histogram(res['histogram']))

    sug = res['suggested_threshold']
    lines.append(f"\n建议起步阈值 (直方图谷底, 启发式): {sug}")
    lines.append("  注: 仅供参考. 请结合上面存活率与你的纯度要求最终决定;")
    lines.append("  分布若非明显双峰, 谷底意义有限, 建议直接看存活率权衡.")
    return '\n'.join(lines)


def main():
    parser = argparse.ArgumentParser(description='分析 ms2_cos 分布以选阈值')
    parser.add_argument('--silac_csv',
                        help='SILAC_mix.csv 路径 (覆盖 config)')
    parser.add_argument('--configpath',
                        default='p_label_efficiency/config.ini',
                        help='从 config 读 [input] silac_csv')
    args = parser.parse_args()

    silac_csv = args.silac_csv
    if not silac_csv:
        config = configparser.ConfigParser(inline_comment_prefixes=(';',))
        config.read(args.configpath)
        silac_csv = config['input']['silac_csv']

    df = pd.read_csv(silac_csv)
    print(format_report(analyze(df)))


if __name__ == '__main__':
    main()
