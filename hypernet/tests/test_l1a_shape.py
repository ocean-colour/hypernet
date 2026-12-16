"""L1A prompts task 8: the shared-p profile fit and the shape rule."""
import numpy as np
import pytest

from hypernet import refspec, srf
from hypernet.wiggles import l1a_shape as ls


def test_decide():
    assert ls.decide(1.9, 2.1, 2.8) == 'gauss'
    assert ls.decide(2.5, 2.9, 2.8) == 'lab'
    assert ls.decide(2.2, 2.6, 2.8) == 'field'
    assert ls.decide(1.9, 2.9, 2.8) == 'lab (undecided)'


def test_shared_p_and_failed_windows():
    rng = np.random.default_rng(1)
    c = 50 * (np.log(ls.P) - np.log(2.6)) ** 2 + rng.uniform(5, 9, (6, 10, 1))
    c[2, 3] = 0.0                                       # a failed window takes no part
    p, lo, hi, _ = ls.shared_p(c, rng, n=200)
    assert p == pytest.approx(2.6, abs=0.02) and lo <= p + 0.01 and hi >= p - 0.01


@pytest.mark.skipif(not refspec.hsrs_available(), reason='HSRS not downloaded')
def test_profile_recovers_shape_width_and_shift():
    from hypernet import emod
    f0 = emod.f0_on_grid(ls.LAM)
    tabs = ls.table(f0)
    x = np.arange(390.0, 400.0, 0.47)
    y = srf.convolve_kernel(ls.LAM, f0, x - 0.07, 2.5 / srf.FWHM_PER_SIGMA, 'supergauss', 2.8)
    y = y * (1 + 0.01 * (x - 395))
    o = ls.profile_window(x, y, 1e-3 * y, tabs)
    assert ls.p_min(o[:, 0]) == pytest.approx(2.8, abs=0.05)
    i = int(np.argmin(np.abs(ls.P - 2.8)))
    assert o[i, 1] == pytest.approx(2.5, abs=0.01) and o[i, 2] == pytest.approx(0.07, abs=0.005)
