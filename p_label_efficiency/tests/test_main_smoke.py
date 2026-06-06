import os
import configparser
import pandas as pd
from p_label_efficiency.tests.pfb_builder import build_pfb
from p_label_efficiency import main as m
from p_label_efficiency import shift_calc as sc


def test_end_to_end(tmp_path):
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_l = light_neutral / z + sc.PROTON
    light_mz = [mono_l + i * sc.NEUTRON / z for i in range(6)]
    inten = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h + i * sc.NEUTRON / z for i in range(6)]

    raw = 'RAWX'
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    build_pfb(os.path.join(pfb_dir, f'{raw}.pfb'), [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0, 'mz': light_mz,
         'intensity': inten},
        {'scan': 2, 'ms_level': 1, 'rt': 10.1, 'mz': heavy_mz,
         'intensity': inten},
        {'scan': 10, 'ms_level': 2, 'rt': 10.0, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 1, 'mono_mz': mono_l},
        {'scan': 20, 'ms_level': 2, 'rt': 10.1, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 2, 'mono_mz': mono_h},
    ])

    csv_in = os.path.join(tmp_path, 'SILAC_mix.csv')
    pd.DataFrame([{
        'File_Name': f'{raw}.10.10.{z}.0.dta', 'Scan_No': 10,
        'Exp.MH+': mh, 'Charge': z, 'Sequence': 'AAPGK', 'Modification': '',
        'fullP_heavy_spec_id': 20, 'zeroP_heavy_spec_id': '',
    }]).to_csv(csv_in, index=False)

    out = os.path.join(tmp_path, 'out.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
    })
    m.run(cfg)

    res = pd.read_csv(out)
    assert res.loc[0, 'k_best'] == 1
    assert res.loc[0, 'p_efficiency'] == 1.0
    assert res.loc[0, 'heavy_source'] == 'fullP'
    assert pd.isna(res.loc[0, 'skip_reason']) or res.loc[0, 'skip_reason'] == ''


def test_bad_row_does_not_abort_batch(tmp_path):
    # 一条坏行 (Exp.MH+ 非数) 不应中止整批, 记 skip_reason=fit_error
    raw = 'RAWY'
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    z, mh = 2, 1000.0
    ln = mh - sc.PROTON
    mono_l = ln / z + sc.PROTON
    light_mz = [mono_l + i * sc.NEUTRON / z for i in range(6)]
    inten = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    build_pfb(os.path.join(pfb_dir, f'{raw}.pfb'), [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0, 'mz': light_mz,
         'intensity': inten},
        {'scan': 10, 'ms_level': 2, 'rt': 10.0, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 1, 'mono_mz': mono_l},
    ])
    csv_in = os.path.join(tmp_path, 'in.csv')
    pd.DataFrame([
        {'File_Name': f'{raw}.10.10.{z}.0.dta', 'Scan_No': 10,
         'Exp.MH+': 'not_a_number', 'Charge': z, 'Sequence': 'AAPGK',
         'Modification': '', 'fullP_heavy_spec_id': 20,
         'zeroP_heavy_spec_id': ''},
    ]).to_csv(csv_in, index=False)
    out = os.path.join(tmp_path, 'out.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
    })
    m.run(cfg)  # 不抛异常
    res = pd.read_csv(out)
    assert res.loc[0, 'skip_reason'] == 'fit_error'


def test_corrupt_pfb_does_not_abort_batch(tmp_path):
    # 一个损坏的 PFB 不应中止整批, 该 raw 的行记 pfb_open_error, 仍写出 csv
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
    # 写一个截断的非法 PFB
    with open(os.path.join(pfb_dir, 'BAD.pfb'), 'wb') as f:
        f.write(b'\x00\x00\x00\x00\x00\x00')  # 不足 header
    csv_in = os.path.join(tmp_path, 'in.csv')
    pd.DataFrame([
        {'File_Name': 'BAD.1.1.2.0.dta', 'Scan_No': 1, 'Exp.MH+': 1000.0,
         'Charge': 2, 'Sequence': 'AAPGK', 'Modification': '',
         'fullP_heavy_spec_id': 2, 'zeroP_heavy_spec_id': ''},
    ]).to_csv(csv_in, index=False)
    out = os.path.join(tmp_path, 'out.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
    })
    m.run(cfg)  # 不抛异常
    res = pd.read_csv(out)
    assert res.loc[0, 'skip_reason'] == 'pfb_open_error'


def test_missing_filename_column_no_abort(tmp_path):
    # File_Name 列缺失不应使整批崩溃
    csv_in = os.path.join(tmp_path, 'in2.csv')
    pd.DataFrame([
        {'Scan_No': 1, 'Exp.MH+': 1000.0, 'Charge': 2, 'Sequence': 'AAPGK',
         'Modification': '', 'fullP_heavy_spec_id': 2,
         'zeroP_heavy_spec_id': ''},
    ]).to_csv(csv_in, index=False)
    out = os.path.join(tmp_path, 'out2.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': os.path.join(tmp_path, 'nopfb'),
                'filename_pattern': '{raw}.pfb', 'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'output': {'outfile': out},
    })
    m.run(cfg)  # 不抛异常
    res = pd.read_csv(out)
    assert len(res) == 1


def test_min_ms2_cos_config_flows_through(tmp_path):
    # [filter] min_ms2_cos 阈值经 config → worker → fit 生效
    raw = 'RAWQ'
    pfb_dir = os.path.join(tmp_path, 'pfb')
    os.makedirs(pfb_dir)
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
        {'scan': 10, 'ms_level': 2, 'rt': 10.0, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 1, 'mono_mz': mono_l},
        {'scan': 20, 'ms_level': 2, 'rt': 10.1, 'mz': [1.0], 'intensity': [1.0],
         'charge': z, 'mh': mh, 'precursor_scan': 2, 'mono_mz': mono_h},
    ])
    csv_in = os.path.join(tmp_path, 'in.csv')
    # fullP 上游 ms2_cos=0.1 (差), 阈值 0.5 → 唯一的 fullP 被挡 → heavy_low_ms2_cos
    pd.DataFrame([{
        'File_Name': f'{raw}.10.10.{z}.0.dta', 'Scan_No': 10, 'Exp.MH+': mh,
        'Charge': z, 'Sequence': 'AAPGK', 'Modification': '',
        'fullP_heavy_spec_id': 20, 'zeroP_heavy_spec_id': '',
        'fullP_ms2_cos': 0.1, 'zeroP_ms2_cos': '',
    }]).to_csv(csv_in, index=False)
    out = os.path.join(tmp_path, 'out.csv')
    cfg = configparser.ConfigParser(inline_comment_prefixes=(';',))
    cfg.read_dict({
        'input': {'silac_csv': csv_in},
        'pfb': {'dir': pfb_dir, 'filename_pattern': '{raw}.pfb',
                'intensity_dtype': 'd'},
        'envelope': {'n_peaks': '6', 'tol_ppm': '20.0'},
        'filter': {'min_ms2_cos': '0.5'},
        'output': {'outfile': out},
    })
    m.run(cfg)
    res = pd.read_csv(out)
    assert res.loc[0, 'skip_reason'] == 'heavy_low_ms2_cos'
