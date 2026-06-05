import os
import numpy as np
import pytest
from p_label_efficiency.tests.pfb_builder import build_pfb
from p_label_efficiency.pfb_reader import PfbReader


def _make(tmp_path):
    p = os.path.join(tmp_path, "r.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0,
         'mz': [400.0, 400.5, 401.0], 'intensity': [5.0, 6.0, 7.0]},
        {'scan': 2, 'ms_level': 2, 'rt': 10.1,
         'mz': [100.0, 200.0], 'intensity': [9.0, 8.0],
         'charge': 3, 'mh': 1200.0, 'precursor_scan': 1, 'mono_mz': 400.0},
        {'scan': 3, 'ms_level': 2, 'rt': 10.2,
         'mz': [50.0], 'intensity': [1.0],
         'charge': 2, 'mh': 800.0, 'precursor_scan': 0, 'mono_mz': 400.0},
    ])
    return p


def test_read_ms1_peaks(tmp_path):
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(1)
    assert s.ms_level == 1
    assert np.allclose(s.mz_array, [400.0, 400.5, 401.0])
    assert np.allclose(s.intensity_array, [5.0, 6.0, 7.0])
    assert s.precursor_scan is None


def test_read_ms2_props(tmp_path):
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(2)
    assert s.ms_level == 2
    assert s.charge == 3
    assert s.precursor_scan == 1
    assert abs(s.monoisotopic_mz - 400.0) < 1e-6


def test_precursor_scan_zero_preserved(tmp_path):
    r = PfbReader(_make(tmp_path))
    s = r.get_spectrum(3)
    assert s.precursor_scan == 0


def test_scan_field_matches_request(tmp_path):
    r = PfbReader(_make(tmp_path))
    assert r.get_spectrum(2).scan_no == 2


def test_missing_scan_raises(tmp_path):
    r = PfbReader(_make(tmp_path))
    with pytest.raises(KeyError):
        r.get_spectrum(99)


def test_wrong_intensity_dtype_raises(tmp_path):
    # 文件按 double 写, 用 'f'(4字节) 打开 → 启动校验应抛 ValueError
    import pytest as _pytest
    p = _make(tmp_path)
    with _pytest.raises(ValueError):
        PfbReader(p, intensity_dtype='f')


def test_float_intensity_decoded_correctly(tmp_path):
    # 文件按 float(4字节) 写, 用 intensity_dtype='f' 打开 → 强度正确解码
    p = os.path.join(tmp_path, "f.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0,
         'mz': [400.0, 401.0], 'intensity': [5.0, 6.0]},
        {'scan': 2, 'ms_level': 1, 'rt': 10.1,
         'mz': [500.0], 'intensity': [7.0]},
    ], inten_dtype='f')
    r = PfbReader(p, intensity_dtype='f')
    s = r.get_spectrum(1)
    assert np.allclose(s.mz_array, [400.0, 401.0])
    assert np.allclose(s.intensity_array, [5.0, 6.0])


def test_wrong_dtype_caught_when_first_spectrum_empty(tmp_path):
    # 首张谱空(pnum=0), 第二张非空; 用错 dtype 仍应在第二张谱被发现
    p = os.path.join(tmp_path, "e.pfb")
    build_pfb(p, [
        {'scan': 1, 'ms_level': 1, 'rt': 10.0, 'mz': [], 'intensity': []},
        {'scan': 2, 'ms_level': 1, 'rt': 10.1,
         'mz': [400.0, 401.0], 'intensity': [5.0, 6.0]},
    ], inten_dtype='d')
    import pytest as _pytest
    with _pytest.raises(ValueError):
        PfbReader(p, intensity_dtype='f')
