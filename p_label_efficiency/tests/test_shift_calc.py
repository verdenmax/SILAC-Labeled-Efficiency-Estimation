import math
from p_label_efficiency import shift_calc as sc


def test_constants_match_spec():
    assert sc.DM_K == 6.020132
    assert sc.DM_R == 10.008275
    assert sc.DM_P_PER == 6.013813
    assert sc.NEUTRON == 1.0033548
    assert sc.PROTON == 1.00727646688


def test_delta_m_total_k0_only_kr():
    assert math.isclose(sc.delta_m_total(1, 0, 0), 6.020132, abs_tol=1e-9)


def test_delta_m_total_with_k():
    expected = 6.020132 + 10.008275 + 2 * 6.013813
    assert math.isclose(sc.delta_m_total(1, 1, 2), expected, abs_tol=1e-9)


def test_heavy_mono_mz_z2():
    light_neutral = 1000.0
    dm = sc.delta_m_total(1, 0, 2)
    mz = (light_neutral + dm) / 2 + sc.PROTON
    assert round(mz, 6) == round((1000.0 + 6.020132 + 2 * 6.013813) / 2
                                 + 1.00727646688, 6)
