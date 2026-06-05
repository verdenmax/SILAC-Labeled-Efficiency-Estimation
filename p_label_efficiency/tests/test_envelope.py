import numpy as np
from p_label_efficiency.envelope import extract_envelope


def _spec():
    mz = np.array([400.0, 400.5, 401.0])
    inten = np.array([10.0, 20.0, 30.0])
    return mz, inten


def test_exact_center_hits_peak():
    mz, inten = _spec()
    out = extract_envelope(mz, inten, [400.0, 400.5, 401.0], tol_ppm=20.0)
    assert list(out) == [10.0, 20.0, 30.0]


def test_no_peak_fills_zero():
    mz, inten = _spec()
    out = extract_envelope(mz, inten, [405.0], tol_ppm=20.0)
    assert out[0] == 0.0


def test_picks_nearest_not_strongest_within_tol():
    mz = np.array([400.001, 400.004])
    inten = np.array([1.0, 999.0])
    out = extract_envelope(mz, inten, [400.000], tol_ppm=20.0)
    assert out[0] == 1.0


def test_ppm_window_excludes_outside():
    mz = np.array([400.02])
    inten = np.array([99.0])
    out = extract_envelope(mz, inten, [400.0], tol_ppm=20.0)
    assert out[0] == 0.0


def test_empty_spectrum():
    out = extract_envelope(np.array([]), np.array([]), [400.0], tol_ppm=20.0)
    assert list(out) == [0.0]
