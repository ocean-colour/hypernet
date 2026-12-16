"""Tests for the rho_w'' budget of :mod:`hypernet.wiggles.phase0b_budget`, on a synthetic
irradiance with Gaussian lines.

Run from the repository root: ``pytest -q hypernet/tests/test_l1a_budget.py``.
"""
import numpy as np
import pytest

from hypernet import srf
from hypernet.wiggles import phase0b_budget as bud

LAM = np.arange(380., 700., 0.01)
E_HR = np.ones(LAM.size)
for _n, _l in zip(srf.LINES['name'], srf.LINES['lam_air']):
    E_HR -= 0.5 * np.exp(-0.5 * ((LAM - _l) / 0.08) ** 2)
GE, GL = np.arange(384., 690., 0.52), np.arange(384.2, 690., 0.51)
ZERO = dict(shift=0., stretch=0.)


def _setup(fE=2.2, fL=2.7, sE=ZERO, sL=ZERO):
    return dict(E=fE, L=fL, scale_E=sE, scale_L=sL)


def test_equal_srfs_leave_only_interpolation():
    h1, h2, h3 = bud.factors(dict(lam=LAM, E=E_HR), GE, GL, _setup(2.5, 2.5))
    m = (GL > 390) & (GL < 680)
    assert np.allclose(h2[m], 1) and np.allclose(h3[m], 1)
    assert 1e-5 < np.abs(h1[m] - 1).max() < 0.02


def test_scale_error_goes_to_h3():
    m = (GL > 390) & (GL < 680)
    em = dict(lam=LAM, E=E_HR)
    a = bud.factors(em, GE, GL, _setup())
    b = bud.factors(em, GE, GL, _setup(sL=dict(shift=0.05, stretch=0.)))
    assert np.allclose(a[2][m], 1)
    assert np.allclose(a[1][m], b[1][m]) and np.abs(b[2][m] - 1).max() > 5e-4


def test_budget_is_exact_and_needs_nosc():
    """A smooth rho_w seen through the processor's Ed: H1 x H2 explains all of rho_w'',
    with alpha12 = 1; using the continuum after subtracting epsilon overstates it."""
    h = bud.factors(dict(lam=LAM, E=E_HR), GE, GL, _setup())
    nosc = (0.02 + 1e-5 * (GL - 500)) * h[0] * h[1]
    r = bud.rho2_budget(nosc, GL, h, 1e-6, refl=nosc - 0.01).set_index('group')
    r = r.loc[['G', 'Hb', 'Mgb', 'NaD']]
    assert (r['left_H12'] < 0.05).all()
    assert r['alpha12_rho2'].values == pytest.approx(1, abs=0.03)
    assert (r['alpha12_rho2_refl'] / r['alpha12_rho2']).values == pytest.approx(2, abs=0.2)
