"""Tests for the Ring check (:mod:`hypernet.wiggles.phase3_ring`) on synthetic input."""
import numpy as np
import pandas as pd
import pytest

from hypernet.wiggles import phase3_ring as pr

W = np.arange(386.0, 700.0, 0.49)
MODEL = 1 + 1e-3 * (W - 500) - 0.2 * np.exp(-0.5 * ((W - 486.13) / 1.2) ** 2)


def test_filling_recovers_a_filled_line():
    depth = 1 - MODEL / (1 + 1e-3 * (W - 500))
    for a in (0.0, 0.05, -0.03):
        rho = 0.01 * (1 + 2e-3 * (W - 486)) * (1 + a * depth)
        for joint in (False, True):
            assert pr.filling(W, rho, MODEL, ('H beta',), joint)[0] == pytest.approx(a, abs=2e-3)


def _data(sky, share, n=400, seed=0):
    """Filling-in = sky * (reflected sky) / rho + share / rho, two instruments."""
    rng = np.random.default_rng(seed)
    rho, rho_sky = rng.uniform(0.003, 0.02, n), rng.uniform(0.002, 0.008, n)
    i = np.arange(n) % 2
    a = (sky * rho_sky + share) / rho + 0.02 * i + rng.normal(0, 0.005, n)
    return pd.DataFrame(dict(a=a, a_abs=a * rho, rho=rho, rho_sky=rho_sky,
                             x=rho_sky / (rho + rho_sky), ld_ed_750=rng.uniform(0.01, 0.3, n),
                             system_id=np.where(i, 'A', 'B'), cal_period='1'))


def test_a_constant_share_of_ed_imitates_a_slope_and_is_told_apart():
    d = _data(0.0, 3e-4)
    assert pr.regress(d)['p'] < 1e-6                                # looks like reflected sky
    r = pr.regress(d, y='a_abs', x='rho_sky')
    assert abs(r['t']) < 3
    assert pr.regress(d, inverse=True)['share'] == pytest.approx(3e-4, rel=0.1)


def test_reflected_sky_is_recovered():
    r = pr.regress(_data(0.1, 0.0), y='a_abs', x='rho_sky')
    assert r['slope'] == pytest.approx(0.1, abs=0.01) and r['p'] < 1e-6


def test_holm():
    np.testing.assert_allclose(pr.holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
