"""L1A prompts task 7: the common window pattern."""
import numpy as np
import pandas as pd
import pytest

from hypernet import refspec, srfcal
from hypernet.wiggles import l1a_window_pattern as wp


@pytest.mark.skipif(not refspec.hsrs_available(), reason='HSRS not downloaded')
def test_window_shift_recovers_a_known_offset():
    from hypernet import whn_srf
    ref = whn_srf.load_reference('air')
    R = wp.smooth_reference(ref, lambda lam: 2.4, 384.0, 890.0)
    for lam in (395.0, 435.0, 515.0, 655.0):
        x = np.arange(lam - 5, lam + 5, 0.47)
        y = (1.0 + 0.01 * (x - lam)) * R(x - 0.12)
        d, err, s = wp.window_shift(x, y, 1e-3 * y, R)
        assert d == pytest.approx(0.12, abs=1e-3) and s < 1e-4


def test_lag_separates_wavelength_from_pixel():
    rng = np.random.default_rng(0)
    g = np.arange(380.0, 600.0, 0.05)
    k = np.exp(-0.5 * (np.arange(-60, 61) * 0.05 / 0.8) ** 2)
    s = np.convolve(rng.normal(size=g.size), k, 'same')
    px = np.arange(440)
    la, lb = 385.0 + 0.47 * px, 386.2 + 0.47 * px       # same pixel, 1.2 nm apart
    fixed_lam = [pd.DataFrame(dict(lam=w, r=np.interp(w, g, s))) for w in (la, lb)]
    r = np.interp(la, g, s)
    fixed_px = [pd.DataFrame(dict(lam=w, r=r)) for w in (la, lb)]
    assert wp.lag_of(*fixed_lam, 390, 570)[0] == pytest.approx(0.0, abs=0.051)
    assert wp.lag_of(*fixed_px, 390, 570)[0] == pytest.approx(1.2, abs=0.051)


def test_committed_pattern_carries_no_shift_or_stretch():
    t = pd.read_csv(wp.PATTERN)
    assert list(t['lam_center']) == list(srfcal.load_window_pattern())
    for c in ('pattern', 'pattern_telluric'):
        _, shift, stretch = wp.detrend(t['lam_center'], t[c])
        assert abs(shift) < 1e-3 and abs(stretch) < 1e-3
    assert srfcal.load_window_pattern(wp.PATTERN)[415.0] == pytest.approx(-0.21, abs=0.03)
