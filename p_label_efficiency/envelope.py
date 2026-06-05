"""在 MS1 谱图中按理论 m/z 取实测峰强度 (容差内取最近峰, 无峰填 0)."""
import numpy as np


def extract_envelope(mz_array, intensity_array, mz_centers, tol_ppm=20.0):
    """对每个理论 m/z, 在 ±tol_ppm 内取**最近**理论值的峰强度.

    Args:
        mz_array: 谱图 m/z (ndarray, 假定升序; 否则内部排序).
        intensity_array: 对应强度.
        mz_centers: 理论 m/z 列表.
        tol_ppm: 容差 (ppm).
    Returns:
        ndarray shape=(len(mz_centers),) float64, 无峰处为 0.
    """
    mz = np.asarray(mz_array, dtype=np.float64)
    inten = np.asarray(intensity_array, dtype=np.float64)
    out = np.zeros(len(mz_centers), dtype=np.float64)

    if mz.size == 0:
        return out

    for idx, center in enumerate(mz_centers):
        tol_da = center * tol_ppm * 1e-6
        lo, hi = center - tol_da, center + tol_da
        in_win = (mz >= lo) & (mz <= hi)
        if not np.any(in_win):
            continue
        cand_mz = mz[in_win]
        cand_inten = inten[in_win]
        # 取最近理论 m/z 的峰
        nearest = np.argmin(np.abs(cand_mz - center))
        out[idx] = cand_inten[nearest]

    return out
