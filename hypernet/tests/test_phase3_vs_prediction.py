"""Tests for measured against predicted (:mod:`hypernet.wiggles.phase3_vs_prediction`)."""
import numpy as np
import pandas as pd
import pytest

from hypernet import srf, srftable
from hypernet.wiggles import phase3_vs_prediction as pv
from hypernet.wiggles.phase3_recompute import TABLE_CAL


def test_halves_leave_out_test_sequences_that_share_a_day_with_cal():
    m = pd.DataFrame([('r1', '20240101T0900', 'cal'), ('r1', '20240101T1200', 'test'),
                      ('r2', '20240101T1200', 'test'), ('r1', '20240102T0900', 'test')],
                     columns=['row', 'sequence_time', 'split'])
    h = pv.halves(m)
    assert [len(h[k]) for k in ('test', 'test_apart', 'cal')] == [3, 2, 1]
    assert list(h['test_apart'].index) == [2, 3]


def test_shape_twin_cases():
    table = srftable.load_srf_table(TABLE_CAL)
    r = table[(table['instrument'] == 'HYPSTAR_122302') & (table['channel'] == 'E')].iloc[0]
    sL, fn = pv.table_srfs(table, 'HYPSTAR_122302', r['cal_period'])
    assert srf.srf_shape(sL)[0] == 'gauss'
    c = {name: (true, told) for name, true, told in fn(sL, 0.05)}
    lam = np.array([550.0])
    assert srf.srf_shape(c['table'][1]) == ('supergauss', pytest.approx(r['shape_p']))
    assert c['table'][1](lam)[0] == pytest.approx(r['fwhm_550'] + 0.05, abs=1e-4)
    assert srf.srf_shape(c['truth_gauss'][0])[0] == 'gauss'
    assert c['truth_gauss'][0](lam)[0] == pytest.approx(r['fwhm_gauss_550'], abs=1e-4)
    assert c['told_gauss'][1](lam)[0] == pytest.approx(r['fwhm_gauss_550'] + 0.05, abs=1e-4)


def test_floor_gives_the_reachable_reduction():
    rows = []
    for i, meths in (('HYPSTAR_122304', dict(linear=4.0, srf=1.0)),
                     ('HYPSTAR_122305', dict(linear_scaled=1.0)),
                     ('HYPSTAR_120242', dict(linear=2.0, srf=1.0)),
                     ('HYPSTAR_121222', dict(linear_scaled=0.5))):
        rows += [dict(system_id=i, method=m, split=s, sequence_time=str(k), excess_solar=v,
                      rho_level=2.0) for m, v in meths.items() for s in ('test', 'cal')
                 for k in range(4)]
    f = pv.floor(pd.DataFrame(rows), n_boot=50).set_index(['half', 'system_id'])
    assert f.loc[('test', 'HYPSTAR_122304'), 'reachable'] == pytest.approx(0.75)
    assert f.loc[('both', 'HYPSTAR_120242'), 'srf_over_partner'] == pytest.approx(2.0)


def test_a_rough_marked_window_is_found():
    rng = np.random.default_rng(0)
    z = rng.normal(size=(20, pv.GRID.size))
    assert pv.windows({('A', m): z for m in ('linear', 'srf')})['p'].min() > 0.01
    for c in pv.MARKED:
        z[:, np.abs(pv.GRID - c) <= 5] *= 2
    w = pv.windows({('A', m): z for m in ('linear', 'srf')})
    assert w['p'].max() < 0.01 and w['marked_over_rest'].min() > 1.5
