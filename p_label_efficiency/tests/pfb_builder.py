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


def build_pfb(path, spectra, inten_dtype='d'):
    """写一个 PFB 文件.

    Args:
        path: 输出路径.
        spectra: list[dict], 每个 dict:
            {'scan':int, 'ms_level':1|2, 'rt':float,
             'mz':[float], 'intensity':[float],
             # MS2 only:
             'charge':int, 'mh':float, 'precursor_scan':int, 'mono_mz':float}
            必须按 scan == 1,2,3,... 连续升序给出.
        inten_dtype: intensity 字宽, 'd'=double(默认) / 'f'=float.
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
        body += struct.pack(f'{pnum}{inten_dtype}', *sp['intensity'])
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
