import numpy as np
from p_label_efficiency.pfb_reader import Spectrum
from p_label_efficiency.fit import fit_psm
from p_label_efficiency import shift_calc as sc


class StubReader:
    """scan -> Spectrum 内存映射."""
    def __init__(self, specs):
        self._specs = specs

    def get_spectrum(self, scan):
        scan = int(scan)
        if scan not in self._specs:
            raise KeyError(scan)
        return self._specs[scan]


def _ms1(scan, mz, inten):
    return Spectrum(scan, 1, 10.0, np.array(mz, float),
                    np.array(inten, float), None, None, None)


def _ms2(scan, precursor, charge):
    return Spectrum(scan, 2, 10.0, np.array([], float), np.array([], float),
                    precursor, 0.0, charge)


def _row(seq, charge, mh, scan_no, fullp, zerop, mod=''):
    return {
        'Sequence': seq, 'Charge': charge, 'Exp.MH+': mh,
        'Scan_No': scan_no, 'Modification': mod,
        'fullP_heavy_spec_id': fullp, 'zeroP_heavy_spec_id': zerop,
    }


def _light_centers(mh, z):
    ln = mh - sc.PROTON
    mono = ln / z + sc.PROTON
    return [mono + i * sc.NEUTRON / z for i in range(6)]


def test_n_p_zero_skips():
    seq, z, mh = 'AAGK', 2, 1000.0
    light_mz = _light_centers(mh, z)
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    specs = {10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in)}
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'n_P_zero'
    assert res.p_efficiency is None
    assert res.n_P == 0


def test_light_precursor_zero_skips():
    row = _row('AAPGK', 2, 500.0, 10, 20, None)
    specs = {10: _ms2(10, 0, 2)}  # 轻标 MS2 precursor=0
    res = fit_psm(row, StubReader(specs))
    assert res.skip_reason == 'light_precursor_zero'


def test_light_mono_missing_skips():
    seq, z, mh = 'AAPGK', 2, 1000.0
    centers = _light_centers(mh, z)
    light_mz = centers[1:]                 # 去掉 M+0
    light_in = [50.0, 20.0, 8.0, 3.0, 1.0]
    specs = {10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in)}
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'light_mono_missing'


def test_perfect_full_label_k_best_equals_nP():
    seq = 'AAPGK'
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]

    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h1 = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h1 + i * sc.NEUTRON / z for i in range(6)]
    specs = {
        10: _ms2(10, 1, z),
        1: _ms1(1, light_mz, light_in),
        20: _ms2(20, 2, z),
        2: _ms1(2, heavy_mz, light_in),
    }
    row = _row(seq, z, mh, 10, 20, None)
    res = fit_psm(row, StubReader(specs))
    assert res.skip_reason in (None, '')
    assert res.n_P == 1
    assert res.k_best == 1
    assert res.p_efficiency == 1.0
    assert len(res.cosine_curve) == 2
    assert res.cosine_curve[1] > res.cosine_curve[0]


def test_tie_picks_smaller_k():
    seq = 'APPGK'
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    dm2 = sc.delta_m_total(1, 0, 2)
    mono1 = (light_neutral + dm1) / z + sc.PROTON
    mono2 = (light_neutral + dm2) / z + sc.PROTON
    hmz, hin = [], []
    for base in (mono1, mono2):
        for i in range(6):
            hmz.append(base + i * sc.NEUTRON / z)
            hin.append(light_in[i])
    specs = {
        10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in),
        20: _ms2(20, 2, z), 2: _ms1(2, hmz, hin),
    }
    row = _row(seq, z, mh, 10, 20, None)
    res = fit_psm(row, StubReader(specs))
    assert res.k_best == 1  # 并列取小


def test_picks_higher_cosine_source():
    seq = 'AAPGK'
    z = 2
    mh = 1000.0
    light_neutral = mh - sc.PROTON
    mono_light = light_neutral / z + sc.PROTON
    light_mz = [mono_light + i * sc.NEUTRON / z for i in range(6)]
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    dm1 = sc.delta_m_total(1, 0, 1)
    mono_h1 = (light_neutral + dm1) / z + sc.PROTON
    heavy_mz = [mono_h1 + i * sc.NEUTRON / z for i in range(6)]
    specs = {
        10: _ms2(10, 1, z), 1: _ms1(1, light_mz, light_in),
        20: _ms2(20, 2, z), 2: _ms1(2, heavy_mz, light_in),
        30: _ms2(30, 3, z), 3: _ms1(3, [9999.0], [1.0]),
    }
    row = _row(seq, z, mh, 10, 20, 30)
    res = fit_psm(row, StubReader(specs))
    assert res.heavy_source == 'fullP'
    assert res.heavy_ms1_scan == 2


def test_none_scan_no_skips_not_crash():
    # Scan_No 为空 → 不抛 TypeError, 记 light_ms2_not_found
    row = _row('AAPGK', 2, 1000.0, None, 20, None)
    res = fit_psm(row, StubReader({}))
    assert res.skip_reason == 'light_ms2_not_found'


def test_light_ms1_not_found_skips():
    # 轻标 MS2 的 precursor 指向不存在的 MS1
    seq, z, mh = 'AAPGK', 2, 1000.0
    specs = {10: _ms2(10, 99, z)}  # precursor=99 不存在
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'light_ms1_not_found'


def test_light_envelope_empty_skips():
    # 轻标 MS1 无任何匹配峰 → v_light 全 0
    seq, z, mh = 'AAPGK', 2, 1000.0
    specs = {10: _ms2(10, 1, z), 1: _ms1(1, [9999.0], [100.0])}
    res = fit_psm(_row(seq, z, mh, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'light_envelope_empty'


def _good_light(specs, mh=1000.0, z=2):
    light_mz = _light_centers(mh, z)
    light_in = [100.0, 50.0, 20.0, 8.0, 3.0, 1.0]
    specs[10] = _ms2(10, 1, z)
    specs[1] = _ms1(1, light_mz, light_in)
    return specs


def test_heavy_ms2_not_found_skips():
    # 轻标正常, 但 fullP/zeroP 重标 MS2 都查不到
    specs = _good_light({})
    res = fit_psm(_row('AAPGK', 2, 1000.0, 10, 77, 88), StubReader(specs))
    assert res.skip_reason == 'heavy_ms2_not_found'


def test_heavy_precursor_zero_skips():
    specs = _good_light({})
    specs[20] = _ms2(20, 0, 2)  # 重标 MS2 precursor=0
    res = fit_psm(_row('AAPGK', 2, 1000.0, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'heavy_precursor_zero'


def test_heavy_ms1_not_found_skips():
    specs = _good_light({})
    specs[20] = _ms2(20, 99, 2)  # 重标 precursor 指向不存在 MS1
    res = fit_psm(_row('AAPGK', 2, 1000.0, 10, 20, None), StubReader(specs))
    assert res.skip_reason == 'heavy_ms1_not_found'


def test_self_scan_conflict_skips():
    # 重标 spec_id == 轻标 Scan_No → 单套自比, 无其它候选 → 整条 skip
    specs = _good_light({})
    res = fit_psm(_row('AAPGK', 2, 1000.0, 10, 10, None), StubReader(specs))
    assert res.skip_reason == 'self_scan_conflict'
