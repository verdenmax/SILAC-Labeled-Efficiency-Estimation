"""SILAC 重标质量平移常数与计算 (K6 / R10 / P 每个 ¹³C5¹⁵N1)."""

DM_K = 6.020132         # K 全重标 (¹³C6)
DM_R = 10.008275        # R 全重标 (¹³C6 + ¹⁵N4)
DM_P_PER = 6.013813     # 每个 P 全重标 (¹³C5 + ¹⁵N1)
NEUTRON = 1.0033548     # 同位素峰间距 (¹³C − ¹²C)
PROTON = 1.00727646688  # 质子质量


def delta_m_total(n_K: int, n_R: int, k: int) -> float:
    """K/R 全重标 + k 个 P 重标的总质量平移 (Da)."""
    return n_K * DM_K + n_R * DM_R + k * DM_P_PER
