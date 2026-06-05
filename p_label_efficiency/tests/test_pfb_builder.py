import os
import struct
from p_label_efficiency.tests.pfb_builder import build_pfb


def test_build_and_raw_read(tmp_path):
    p = os.path.join(tmp_path, "t.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0,
         'mz': [400.0, 401.0], 'intensity': [5.0, 6.0]},
        {'scan': 2, 'ms_level': 2, 'rt': 10.1,
         'mz': [100.0], 'intensity': [9.0],
         'charge': 2, 'mh': 801.0, 'precursor_scan': 1, 'mono_mz': 400.5},
    ])
    with open(p, 'rb') as f:
        f.read(12)
        addr_list_addr = struct.unpack('q', f.read(8))[0]
        total = struct.unpack('i', f.read(4))[0]
        assert total == 2
        f.seek(addr_list_addr)
        addr_list = struct.unpack(f'{total}q', f.read(total * 8))
        assert len(addr_list) == 2
        f.seek(addr_list[1])
        plen = struct.unpack('i', f.read(4))[0]
        prop = f.read(plen).decode('utf-8').split('\t')
        assert prop[0] == '2' and prop[1] == '2'
        assert prop[9] == '1'
        pnum = struct.unpack('i', f.read(4))[0]
        assert pnum == 1
