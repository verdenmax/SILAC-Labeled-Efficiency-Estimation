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

    readers = {}  # raw -> PfbReader (按 raw 复用); None 表示该 raw 不可用
    reader_errors = {}  # raw -> skip_reason ('pfb_not_found' / 'pfb_open_error')
    out_rows = []

    try:
        with Progress() as progress:
            task = progress.add_task("[cyan]Fitting...", total=len(df))
            for _, row in df.iterrows():
                row_d = row.to_dict()
                raw = raw_from_filename(row_d.get('File_Name', ''))

                if raw not in readers:
                    pfb_path = os.path.join(pfb_dir, pattern.format(raw=raw))
                    if not os.path.exists(pfb_path):
                        readers[raw] = None
                        reader_errors[raw] = 'pfb_not_found'
                        logging.warning("缺 PFB: %s", pfb_path)
                    else:
                        try:
                            readers[raw] = PfbReader(
                                pfb_path, intensity_dtype=intensity_dtype)
                        except Exception as e:  # 损坏/字宽错配不可中止整批
                            readers[raw] = None
                            reader_errors[raw] = 'pfb_open_error'
                            logging.warning("打开 PFB 失败 %s: %s", pfb_path, e)
                reader = readers[raw]

                if reader is None:
                    res_d = {c: None for c in OUTPUT_COLS}
                    res_d['skip_reason'] = reader_errors.get(
                        raw, 'pfb_not_found')
                    res_d['n_P'] = str(row_d.get('Sequence', '')).count('P')
                else:
                    try:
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
                    except Exception as e:  # 单行异常不可中止整批 (spec §6)
                        logging.warning("行 fit 失败 (%s): %s",
                                        row_d.get('File_Name'), e)
                        res_d = {c: None for c in OUTPUT_COLS}
                        res_d['skip_reason'] = 'fit_error'
                        res_d['n_P'] = str(
                            row_d.get('Sequence', '')).count('P')
                row_d.update(res_d)
                out_rows.append(row_d)
                progress.update(task, advance=1)
    finally:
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
