"""Tests for the Phase 3 recomputation of rho_w (:mod:`hypernet.wiggles.phase3_recompute`).

Tier 1 uses synthetic arrays; Tier 2 reads Kevin's VEIT sample (2026-06-04), which is not one
of the 224 sequences, and skips without it.
"""
import os

import numpy as np
import pytest

from hypernet import edinterp
from hypernet import whn_l1a as wl
from hypernet.wiggles import phase3_recompute as p3

VEIT = dict(site='VEIT', seq_time='20260604T0845')


def _files():
    try:
        f = wl.sequence_files(**VEIT)
    except Exception:
        return None
    return f if all(p in f for p in wl.PRODUCTS) else None


needs_data = pytest.mark.skipif(_files() is None, reason='needs the VEIT L1A sample')


def test_time_interpolation_is_cosine_corrected():
    t, z = np.array([0.0, 100.0]), np.array([40.0, 50.0])
    k = np.array([[2.0], [3.0]])
    E = k * np.cos(np.radians(z))                   # constant apart from the cosine
    out = p3.in_time(E, t, z, np.array([-5.0, 25.0, 200.0]), np.array([39.0, 43.0, 51.0]))
    np.testing.assert_allclose(out, k * np.cos(np.radians([39.0, 43.0, 51.0])))
    one = p3.in_time(E[:, :1], t[:1], z[:1], np.array([50.0, 60.0]), np.array([40.0, 40.0]))
    np.testing.assert_allclose(one, np.repeat(E[:, :1], 2, axis=1))


def test_series_average_leaves_out_flagged_scans():
    bit = 1 << p3.FLAG_BIT['outliers']
    irr = dict(scans=np.array([[1.0, 99.0, 3.0, 5.0]]), series_id=np.array([7, 7, 2, 2]),
               time=np.array([10, 12, 2, 4]), sza=np.array([30.0, 60.0, 31.0, 33.0]),
               quality_flag=np.array([0, bit, 0, 1 << p3.FLAG_BIT['simil_fail']]))
    E, t, z = p3.series_average(irr)
    np.testing.assert_allclose(E, [[4.0, 1.0]])     # ordered in time, not by id
    np.testing.assert_allclose(t, [3.0, 10.0])
    np.testing.assert_allclose(z, [32.0, 30.0])


def test_epsilon_removes_the_similarity_offset():
    w = np.arange(400.0, 900.0)
    rho = np.where(w > 825, 0.01, p3.ALPHA * 0.01)[:, None]       # ratio alpha at 780 / 870
    nosc, refl, eps = p3.reflectance((rho + 0.004) / np.pi, np.ones((w.size, 1)), w)
    np.testing.assert_allclose(eps, 0.004)
    np.testing.assert_allclose(refl, rho)


@needs_data
def test_veit_sample_is_reproduced():
    import xarray as xr
    from hypernet import srftable
    f = _files()
    with xr.open_dataset(f['L1C_ALL']) as d:
        names = d['quality_flag'].attrs['flag_meanings'].split()
    assert {n: i for i, n in enumerate(names)} == p3.FLAG_BIT
    irr, l1c, l2a = (wl.load_l1a_irr(f['L1A_IRR']), wl.load_l1c(f['L1C_ALL']),
                     wl.load_l2a(f['L2A_REF']))
    table = srftable.load_srf_table(p3.TABLE_CAL)
    s = {c: srftable.scale_for('HYPSTAR_122304', c, VEIT['seq_time'], table) for c in ('E', 'Ld')}
    res, chosen, ok = p3.recompute(irr, l1c, 'HYPSTAR_122304', VEIT['seq_time'], s, table, 15.0)
    c = p3.check(res, ok, l1c, l2a)
    assert chosen == 'srf' and c['reproduced'] and c['refl_max'] < 1e-5
    # the same scales were given both ways, so the two routes must agree
    np.testing.assert_allclose(res['srf']['ed'], res['srf_period']['ed'])
    # the product is linear_scaled in the water and O2 regions, srf away from them, and
    # between the two in the change-over
    s = edinterp.linear_share(l1c['wave'], edinterp.LINEAR_WATER + edinterp.LINEAR_O2)
    a, b, c = (res[k]['ed'] for k in ('product', 'linear_scaled', 'srf'))
    np.testing.assert_array_equal(a[s == 1], b[s == 1])
    np.testing.assert_array_equal(a[s == 0], c[s == 0])
    assert ((s > 0) & (s < 1)).sum() > 20
    np.testing.assert_allclose(a, s[:, None] * b + (1 - s[:, None]) * c, rtol=1e-12)
    assert os.path.basename(p3.TABLE_CAL) == 'srf_table_cal.csv'
