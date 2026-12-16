"""Tests for the gate G3 checks (:mod:`hypernet.wiggles.phase3_g3_numbers`)."""
import pandas as pd

from hypernet.wiggles import phase3_g3_numbers as g3


def test_each_fixed_check_can_fail_on_its_own():
    ids = ['HYPSTAR_122302', 'HYPSTAR_122304', 'HYPSTAR_121231', 'HYPSTAR_122305']
    cmp = pd.DataFrame([dict(system_id=i, half='test', line='solar', method='srf', n=30,
                             n_defined=30, measured=m, lo=0, hi=1, predicted=0.72, minimum=0.54,
                             improved=1.0)
                        for i, m in zip(ids, (0.60, 0.51, 0.0, 0.0))])
    per = pd.DataFrame([dict(system_id=i, split='test', cal_period='all', method='linear_scaled',
                             excess_ratio=e, excess_ratio_lo=0.9, excess_ratio_hi=2, rms_ratio=1.0)
                        for i, e in zip(ids[2:], (1.19, 1.05))])
    away = pd.DataFrame([dict(system_id=i, split='test', away_ratio=0.9, min_away=0.8,
                              max_away=1.05, ok=i != 'HYPSTAR_122305') for i in ids])
    fl = pd.DataFrame([dict(half='both', system_id='HYPSTAR_122304', reachable=0.59)])
    v = g3.verdict(cmp, per, away, fl).set_index('system_id')
    assert v['passed'].tolist() == [True, False, False, False]
    assert (v.loc['HYPSTAR_122304', ['gain', 'most', 'away']].tolist()) == [False, True, True]
    assert (v.loc['HYPSTAR_121231', ['no_harm', 'away']].tolist()) == [False, True]
    assert (v.loc['HYPSTAR_122305', ['no_harm', 'away']].tolist()) == [True, False]
