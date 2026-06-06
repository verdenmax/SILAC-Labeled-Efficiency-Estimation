import os
import configparser
import pandas as pd
from p_label_efficiency.tests.pfb_builder import build_pfb
from p_label_efficiency import main as m
from p_label_efficiency import shift_calc as sc


def _build_raw(pfb_dir, raw):
    z, mh = 2, 1000.0
    ln = mh - sc.PROTON
    mono_l = ln / z + sc.PROTON
    light_mz = [mono_l + i * sc.NEUTRON / z for i in range(6)]
    inten = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h = (ln + dm1) / z + sc.PROTON
    heavy_mz = [mono_h + i * sc.NEUTRON / z for i in range(6)]
    build_pfb(os.path.join(pfb_dir, f'{raw}.pfb'), [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0, 'mz': light_mz,
         'intensity': inten},
        {'scan': 2, 'ms_level': 1, 'rt': 10.1, 'mz': heavy_mz,
         'intensity': inten},
        {'scan': 10, 'ms_level': 2, 'rt': 10.0, 'mz': [1.0],
         'intensity': [1.0], 'charge': z, 'mh': mh, 'precursor_scan': 1,
         'mono_mz': mono_l},
        {'scan': 20, 'ms_level': 2, 'rt': 10.1, 'mz': [1.0],
         'intensity': [1.0], 'charge': z, 'mh': mh, 'precursor_scan': 2,
         'mono_mz': mono_h},
    ])
    return z, mh


def _row(raw, z, mh, seq='AAPGK'):
    return {'File_Name': f'{raw}.10.10.{z}.0.dta', 'Scan_No': 10,
            'Exp.MH+': mh, 'Charge': z, 'Sequence': seq, 'Modification': '',
            'fullP_heavy_spec_id': 20, 'zeroP_heavy_spec_id': ''}


def _cfg(csv_in, pfb_dir, out, processes):
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
        'run': {'processes': str(processes)},
    })
    return cfg


def test_process_raw_worker(tmp_path):
    # 直接单测 worker 函数: 一个 raw 多行, 返回 (orig_idx, result_dict)
    from p_label_efficiency.main import _process_raw
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    z, mh = _build_raw(pfb_dir, 'RAWA')
    pfb_path = os.path.join(pfb_dir, 'RAWA.pfb')
    indexed = [(0, _row('RAWA', z, mh, 'AAPGK')),
               (1, _row('RAWA', z, mh, 'AAGK'))]  # 第二条无 P
    out = dict(_process_raw('RAWA', pfb_path, indexed, 6, 20.0, 'd'))
    assert out[0]['k_best'] == 1
    assert out[0]['p_efficiency'] == 1.0
    assert out[1]['skip_reason'] == 'n_P_zero'


def test_multiprocess_two_raws_order_preserved(tmp_path):
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    z, mh = _build_raw(pfb_dir, 'RAWA')
    _build_raw(pfb_dir, 'RAWB')
    order = ['RAWA', 'RAWB', 'RAWA', 'RAWB', 'RAWA']
    rows = [_row(raw, z, mh) for raw in order]
    csv_in = os.path.join(tmp_path, 'in.csv')
    pd.DataFrame(rows).to_csv(csv_in, index=False)
    out = os.path.join(tmp_path, 'out.csv')
    m.run(_cfg(csv_in, pfb_dir, out, processes=2))
    res = pd.read_csv(out)
    assert len(res) == 5
    assert list(res['k_best']) == [1, 1, 1, 1, 1]
    # 输出保持输入行序
    assert list(res['File_Name']) == [f'{r}.10.10.{z}.0.dta' for r in order]


def test_multiprocess_matches_singleprocess(tmp_path):
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    z, mh = _build_raw(pfb_dir, 'RAWA')
    _build_raw(pfb_dir, 'RAWB')
    rows = [_row(r, z, mh) for r in ['RAWA', 'RAWB', 'RAWA']]
    csv_in = os.path.join(tmp_path, 'in.csv')
    pd.DataFrame(rows).to_csv(csv_in, index=False)
    o1 = os.path.join(tmp_path, 'o1.csv')
    o2 = os.path.join(tmp_path, 'o2.csv')
    m.run(_cfg(csv_in, pfb_dir, o1, processes=1))
    m.run(_cfg(csv_in, pfb_dir, o2, processes=2))
    pd.testing.assert_frame_equal(pd.read_csv(o1), pd.read_csv(o2))
