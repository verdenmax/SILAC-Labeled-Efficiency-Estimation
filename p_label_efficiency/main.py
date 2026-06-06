"""CLI: 读 SILAC_mix.csv → 每行 fit_psm → 追加列写出新 csv.

按 raw (PFB 文件) 分组并行: 每个进程处理一个 .pfb 的全部行, 各自开一次
PfbReader (文件句柄不跨进程), 输出按原始行序重组.

用法:
    python3 -m p_label_efficiency.main --configpath p_label_efficiency/config.ini
"""
import argparse
import configparser
import logging
import math
import os
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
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


def _result_from_fit(res):
    """FitResult → 输出列 dict."""
    return {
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


def _empty_result(skip_reason, n_P):
    d = {c: None for c in OUTPUT_COLS}
    d['skip_reason'] = skip_reason
    d['n_P'] = n_P
    return d


def _process_raw(raw, pfb_path, indexed_rows, n_peaks, tol_ppm,
                 intensity_dtype, min_ms2_cos=0.0):
    """worker (进程级): 处理一个 raw 的全部行.

    Args:
        raw: raw 名 (仅日志用).
        pfb_path: 该 raw 的 .pfb 路径 (可能不存在).
        indexed_rows: list[(orig_idx, row_dict)].
    Returns:
        list[(orig_idx, result_dict)].
    """
    reader = None
    open_error = None
    if not pfb_path or not os.path.exists(pfb_path):
        open_error = 'pfb_not_found'
    else:
        try:
            reader = PfbReader(pfb_path, intensity_dtype=intensity_dtype)
        except Exception:
            open_error = 'pfb_open_error'

    out = []
    try:
        for idx, row_d in indexed_rows:
            n_P = str(row_d.get('Sequence', '')).count('P')
            if reader is None:
                res_d = _empty_result(open_error, n_P)
            else:
                try:
                    res = fit_psm(row_d, reader, n_envelope=n_peaks,
                                  tol_ppm=tol_ppm, min_ms2_cos=min_ms2_cos)
                    res_d = _result_from_fit(res)
                except Exception:
                    res_d = _empty_result('fit_error', n_P)
            out.append((idx, res_d))
    finally:
        if reader is not None:
            reader.close()
    return out


def run(config):
    silac_csv = config['input']['silac_csv']
    pfb_dir = config['pfb']['dir']
    pattern = config['pfb'].get('filename_pattern', '{raw}.pfb')
    intensity_dtype = config['pfb'].get('intensity_dtype', 'd')
    tol_ppm = config.getfloat('envelope', 'tol_ppm', fallback=20.0)
    n_peaks = config.getint('envelope', 'n_peaks', fallback=6)
    outfile = config['output']['outfile']
    processes_cfg = config.getint('run', 'processes', fallback=0)  # 0=自动
    min_ms2_cos = config.getfloat('filter', 'min_ms2_cos', fallback=0.0)

    df = pd.read_csv(silac_csv)
    n = len(df)
    logging.info("读取 %d 行 PSM 从 %s", n, silac_csv)

    records = df.to_dict('records')

    # 按 raw 分组, 保留原始行序号
    groups = {}  # raw -> list[(orig_idx, row_dict)]
    for idx, row_d in enumerate(records):
        raw = raw_from_filename(row_d.get('File_Name', ''))
        groups.setdefault(raw, []).append((idx, row_d))

    n_raws = len(groups)
    if processes_cfg and processes_cfg > 0:
        workers = processes_cfg
    else:
        workers = min(os.cpu_count() or 1, n_raws) if n_raws else 1
    if n_raws:
        workers = min(workers, n_raws)  # 进程数不超过 raw 数
    workers = max(1, workers)
    logging.info("raw 文件数 %d, 使用进程数 %d", n_raws, workers)

    tasks = []  # (raw, pfb_path, indexed_rows)
    for raw, indexed_rows in groups.items():
        pfb_path = os.path.join(pfb_dir, pattern.format(raw=raw))
        tasks.append((raw, pfb_path, indexed_rows))

    results = [None] * n  # orig_idx -> 合并后的行 dict

    def _merge(group_results):
        for idx, res_d in group_results:
            merged = dict(records[idx])
            merged.update(res_d)
            results[idx] = merged

    with Progress() as progress:
        ptask = progress.add_task("[cyan]Fitting...", total=n)
        if workers == 1:
            for raw, pfb_path, indexed_rows in tasks:
                gr = _process_raw(raw, pfb_path, indexed_rows, n_peaks,
                                  tol_ppm, intensity_dtype, min_ms2_cos)
                _merge(gr)
                progress.update(ptask, advance=len(gr))
        else:
            with ProcessPoolExecutor(max_workers=workers) as executor:
                futures = [
                    executor.submit(_process_raw, raw, pfb_path, indexed_rows,
                                    n_peaks, tol_ppm, intensity_dtype,
                                    min_ms2_cos)
                    for raw, pfb_path, indexed_rows in tasks
                ]
                for fut in as_completed(futures):
                    gr = fut.result()
                    _merge(gr)
                    progress.update(ptask, advance=len(gr))

    pd.DataFrame(results).to_csv(outfile, index=False)
    logging.info("写出 %s", outfile)
    print(f"结果已保存到 {outfile}")

    report = format_summary(summarize([r for r in results if r is not None]))
    print("\n" + report)
    summary_path = outfile + '.summary.txt'
    with open(summary_path, 'w') as f:
        f.write(report + '\n')
    print(f"\n统计报告已保存到 {summary_path}")


def _is_success(reason):
    if reason is None:
        return True
    if isinstance(reason, float) and math.isnan(reason):
        return True
    return str(reason).strip() == ''


def summarize(records):
    """统计 plabel 结果. 返回 dict:
        total / n_success / eff_stats(dict) / reason_counts(dict).
    成功 = skip_reason 为空; eff_stats 基于成功行的 p_efficiency.
    """
    total = len(records)
    reason_counts = Counter()
    effs = []
    for r in records:
        if _is_success(r.get('skip_reason')):
            reason_counts['(success)'] += 1
            eff = r.get('p_efficiency')
            if eff is not None and not (isinstance(eff, float)
                                        and math.isnan(eff)):
                effs.append(float(eff))
        else:
            reason_counts[str(r.get('skip_reason'))] += 1

    arr = np.array(effs, dtype=float)
    eff_stats = {}
    if arr.size:
        eff_stats = {
            'n': int(arr.size),
            'mean': float(np.mean(arr)),
            'median': float(np.median(arr)),
            'std': float(np.std(arr)),
            'min': float(arr.min()),
            'p25': float(np.percentile(arr, 25)),
            'p75': float(np.percentile(arr, 75)),
            'max': float(arr.max()),
        }
    return {
        'total': total,
        'n_success': reason_counts.get('(success)', 0),
        'eff_stats': eff_stats,
        'reason_counts': dict(reason_counts),
    }


def format_summary(s):
    total = s['total']

    def pct(x):
        return f"{(x / total * 100):.1f}%" if total else "0.0%"

    lines = []
    lines.append("==================== plabel 运行统计 ====================")
    lines.append(f"总行数: {total}")
    lines.append(f"成功有效: {s['n_success']} ({pct(s['n_success'])})")

    st = s['eff_stats']
    lines.append("\n标记效率 p_efficiency (成功行):")
    if st:
        lines.append(f"  count={st['n']}  mean={st['mean']:.4f}  "
                     f"median={st['median']:.4f}  std={st['std']:.4f}")
        lines.append(f"  min={st['min']:.4f}  P25={st['p25']:.4f}  "
                     f"P75={st['p75']:.4f}  max={st['max']:.4f}")
    else:
        lines.append("  (无成功行)")

    lines.append("\n跳过原因分布 (按计数降序):")
    for reason, cnt in sorted(s['reason_counts'].items(),
                              key=lambda kv: kv[1], reverse=True):
        lines.append(f"  {reason:22} {cnt:>10}  ({pct(cnt)})")
    return '\n'.join(lines)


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
