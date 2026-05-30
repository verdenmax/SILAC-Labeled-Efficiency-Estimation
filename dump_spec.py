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
