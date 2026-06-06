import numpy as np
import pandas as pd
from p_label_efficiency.ms2cos_stats import analyze


def _bimodal_df():
    # 50 个高分 (~0.9), 50 个低分 (~0.2), 放在 fullP_ms2_cos
    high = [0.88, 0.90, 0.92, 0.91, 0.89] * 10
    low = [0.18, 0.20, 0.22, 0.19, 0.21] * 10
    full = high + low
    zero = [np.nan] * len(full)  # 全 P=0 情形, zeroP 缺失
    return pd.DataFrame({'fullP_ms2_cos': full, 'zeroP_ms2_cos': zero})


def test_counts_and_valid():
    res = analyze(_bimodal_df())
    assert res['n_rows'] == 100
    assert res['n_valid'] == 100  # 合并 max 后均有效 (fullP 都有值)


def test_survival_fraction():
    res = analyze(_bimodal_df())
    # 阈值 0.5: 只有 50 个高分存活 → 0.5
    s = dict(res['survival'])
    assert abs(s[0.5] - 0.5) < 1e-9
    # 阈值 0.3 仍只留高分 (低分约 0.2 < 0.3)
    assert abs(s[0.3] - 0.5) < 1e-9


def test_suggested_threshold_in_valley():
    res = analyze(_bimodal_df())
    # 双峰在 0.2 / 0.9, 谷底建议阈值应落在中间区间
    assert 0.3 <= res['suggested_threshold'] <= 0.75


def test_takes_rowwise_max_of_two_sources():
    # fullP 低 zeroP 高 → 合并取 max, 应按高分存活
    df = pd.DataFrame({'fullP_ms2_cos': [0.1, 0.1],
                       'zeroP_ms2_cos': [0.9, 0.95]})
    res = analyze(df)
    s = dict(res['survival'])
    assert abs(s[0.5] - 1.0) < 1e-9  # 两行都靠 zeroP 存活


def test_all_nan_row_excluded():
    df = pd.DataFrame({'fullP_ms2_cos': [0.8, np.nan],
                       'zeroP_ms2_cos': [np.nan, np.nan]})
    res = analyze(df)
    assert res['n_rows'] == 2
    assert res['n_valid'] == 1  # 第二行两套全空, 不计入
