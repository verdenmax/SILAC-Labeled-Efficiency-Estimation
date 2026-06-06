"""单条 PSM: 轻标 envelope 模板 → 重标 k 平移 cosine 曲线 → 选 k / 选 fullP|zeroP."""
from dataclasses import dataclass
from typing import Optional

import numpy as np

from . import shift_calc as sc
from .envelope import extract_envelope


@dataclass
class FitResult:
    light_ms1_scan: Optional[int] = None
    heavy_ms1_scan: Optional[int] = None
    heavy_source: Optional[str] = None       # 'fullP' / 'zeroP'
    light_envelope: Optional[list] = None
    n_P: int = 0
    cosine_curve: Optional[list] = None
    k_best: Optional[int] = None
    p_efficiency: Optional[float] = None
    skip_reason: Optional[str] = None


def _cosine(a, b):
    na = np.linalg.norm(a)
    nb = np.linalg.norm(b)
    if na == 0 or nb == 0:
        return 0.0
    return float(np.dot(a, b) / (na * nb))


def _safe_int(v):
    try:
        if v is None:
            return None
        s = str(v).strip()
        if s == '' or s.lower() == 'nan':
            return None
        return int(float(s))
    except (TypeError, ValueError):
        return None


def _safe_float(v):
    try:
        if v is None:
            return None
        s = str(v).strip()
        if s == '' or s.lower() == 'nan':
            return None
        return float(s)
    except (TypeError, ValueError):
        return None


def fit_psm(psm_row, reader, n_envelope=6, tol_ppm=20.0, min_ms2_cos=0.0):
    """对单条 PSM 拟合 P 重标个数. 返回 FitResult.

    min_ms2_cos > 0 时启用上游质量门: 某套 (fullP/zeroP) 仅当其上游
    `{name}_ms2_cos` 为有效数且 ≥ min_ms2_cos 才参与下游选择; 否则剔除.
    两套都被剔除 → skip_reason='heavy_low_ms2_cos'. (=0 时不过滤)
    """
    res = FitResult()
    seq = str(psm_row['Sequence'])
    n_P = seq.count('P')
    n_K = seq.count('K')
    n_R = seq.count('R')
    res.n_P = n_P

    z_light = _safe_int(psm_row.get('Charge')) or 1
    z_light = max(z_light, 1)
    mh = float(psm_row['Exp.MH+'])
    light_neutral = mh - sc.PROTON
    mono_mz_light = light_neutral / z_light + sc.PROTON
    light_centers = [mono_mz_light + i * sc.NEUTRON / z_light
                     for i in range(n_envelope)]

    light_ms2_scan = _safe_int(psm_row.get('Scan_No'))

    # ── 轻标 MS2 → precursor ─────────────────────────────────
    if light_ms2_scan is None:
        res.skip_reason = 'light_ms2_not_found'
        return res
    try:
        light_ms2 = reader.get_spectrum(light_ms2_scan)
    except KeyError:
        res.skip_reason = 'light_ms2_not_found'
        return res
    if not light_ms2.precursor_scan:   # 0 or None
        res.skip_reason = 'light_precursor_zero'
        return res
    res.light_ms1_scan = light_ms2.precursor_scan

    # ── 轻标 MS1 → v_light ───────────────────────────────────
    try:
        light_ms1 = reader.get_spectrum(light_ms2.precursor_scan)
    except KeyError:
        res.skip_reason = 'light_ms1_not_found'
        return res
    v_light = extract_envelope(light_ms1.mz_array, light_ms1.intensity_array,
                               light_centers, tol_ppm)
    res.light_envelope = [float(x) for x in v_light]
    if not np.any(v_light):
        res.skip_reason = 'light_envelope_empty'
        return res
    if v_light[0] == 0:
        res.skip_reason = 'light_mono_missing'
        return res

    # ── n_P=0 → 跳过拟合 ─────────────────────────────────────
    if n_P == 0:
        res.skip_reason = 'n_P_zero'
        return res

    # ── 对 fullP / zeroP 各跑一套, 取 max(cosine) 更高者 ────────
    sources = [
        ('fullP', _safe_int(psm_row.get('fullP_heavy_spec_id'))),
        ('zeroP', _safe_int(psm_row.get('zeroP_heavy_spec_id'))),
    ]
    best = None  # (max_cos, source_name, heavy_ms1_scan, cosine_curve, k_best)
    heavy_skip = None

    for name, hid in sources:
        if hid is None:
            continue
        # 上游 ms2 质量门: ms2_cos 低于阈值 (或缺失) 的源不参与选择
        if min_ms2_cos > 0:
            up_cos = _safe_float(psm_row.get(f'{name}_ms2_cos'))
            if up_cos is None or up_cos < min_ms2_cos:
                heavy_skip = heavy_skip or 'heavy_low_ms2_cos'
                continue
        if hid == light_ms2_scan:
            heavy_skip = heavy_skip or 'self_scan_conflict'
            continue
        try:
            heavy_ms2 = reader.get_spectrum(hid)
        except KeyError:
            heavy_skip = heavy_skip or 'heavy_ms2_not_found'
            continue
        if not heavy_ms2.precursor_scan:
            heavy_skip = heavy_skip or 'heavy_precursor_zero'
            continue
        try:
            heavy_ms1 = reader.get_spectrum(heavy_ms2.precursor_scan)
        except KeyError:
            heavy_skip = heavy_skip or 'heavy_ms1_not_found'
            continue
        z_heavy = max(heavy_ms2.charge or z_light, 1)

        curve = []
        for k in range(n_P + 1):
            dm = sc.delta_m_total(n_K, n_R, k)
            mono_h = (light_neutral + dm) / z_heavy + sc.PROTON
            centers = [mono_h + i * sc.NEUTRON / z_heavy
                       for i in range(n_envelope)]
            v_h = extract_envelope(heavy_ms1.mz_array,
                                   heavy_ms1.intensity_array, centers, tol_ppm)
            curve.append(_cosine(v_light, v_h))

        k_best = int(np.argmax(curve))   # 并列取较小 k (argmax 默认)
        max_cos = curve[k_best]
        cand = (max_cos, name, heavy_ms2.precursor_scan, curve, k_best)
        if best is None or max_cos > best[0]:
            best = cand

    if best is None:
        res.skip_reason = heavy_skip or 'heavy_ms2_not_found'
        return res

    _, name, h_ms1, curve, k_best = best
    res.heavy_source = name
    res.heavy_ms1_scan = h_ms1
    res.cosine_curve = [float(c) for c in curve]
    res.k_best = k_best
    res.p_efficiency = k_best / n_P
    return res
