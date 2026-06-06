from p_label_efficiency.main import summarize, format_summary


def _rec(skip, eff):
    return {'skip_reason': skip, 'p_efficiency': eff}


def test_summarize_counts_and_stats():
    records = [
        _rec(None, 0.5),
        _rec(None, 1.0),
        _rec(None, 0.0),
        _rec('n_P_zero', None),
        _rec('heavy_ms2_not_found', None),
        _rec('heavy_ms2_not_found', None),
    ]
    s = summarize(records)
    assert s['total'] == 6
    assert s['n_success'] == 3
    st = s['eff_stats']
    assert st['n'] == 3
    assert abs(st['mean'] - 0.5) < 1e-9
    assert abs(st['median'] - 0.5) < 1e-9
    assert st['min'] == 0.0 and st['max'] == 1.0
    rc = s['reason_counts']
    assert rc['n_P_zero'] == 1
    assert rc['heavy_ms2_not_found'] == 2


def test_summarize_treats_empty_and_nan_as_success():
    import math
    records = [_rec('', 0.4), _rec(float('nan'), 0.6), _rec(None, 0.8)]
    s = summarize(records)
    assert s['n_success'] == 3
    assert s['eff_stats']['n'] == 3
    assert math.isclose(s['eff_stats']['mean'], 0.6)


def test_summarize_no_success():
    s = summarize([_rec('n_P_zero', None)])
    assert s['n_success'] == 0
    assert s['eff_stats'] == {}


def test_format_summary_contains_key_fields():
    s = summarize([_rec(None, 0.5), _rec('n_P_zero', None)])
    text = format_summary(s)
    assert '总行数' in text
    assert '成功有效' in text
    assert 'p_efficiency' in text
    assert 'n_P_zero' in text
