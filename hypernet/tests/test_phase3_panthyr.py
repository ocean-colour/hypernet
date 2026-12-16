"""Tests for the PANTHYR control (:mod:`hypernet.wiggles.phase3_panthyr`) on synthetic input."""
import numpy as np
import pandas as pd
import pytest

from hypernet.wiggles import phase3_panthyr as pp

W = np.arange(350.0, 1000.0, 0.49)
G = np.arange(355.0, 945.1, 2.5)


def test_smoothing_widens_a_line_and_keeps_its_area():
    s0, f = 2.7 / 2.3548, np.sqrt(10.0 ** 2 - 2.7 ** 2)
    y = 1 - 0.2 * np.exp(-0.5 * ((W - 517.5) / s0) ** 2)
    out = pp.smooth(W, y, f, G)
    ok = np.isfinite(out)
    assert (1 - out[ok]).sum() * 2.5 == pytest.approx(0.2 * s0 * np.sqrt(2 * np.pi), rel=1e-3)
    assert (1 - out[ok]).max() == pytest.approx(0.2 * 2.7 / 10.0, rel=1e-3)
    assert np.isnan(out[0]) and np.isfinite(pp.smooth(W, y, f, np.array([400.0, 900.0]))).all()


def test_pairs_take_the_nearest_spectrum_of_the_same_day():
    p = pd.DataFrame(dict(path=list('abcd'), datetime=pd.to_datetime([
        '2024-05-01T23:50', '2024-05-02T09:00', '2024-05-02T10:10', '2024-05-02T10:30'])))
    m = pd.DataFrame(dict(sequence_time=['20240502T0010', '20240502T1005', '20240503T0000']))
    r = pp.pairs(m, p)
    assert [x['path_p'] for x in r] == ['b', 'c']          # never the day before; no day: no pair
    assert r[1]['dt_min'] == pytest.approx(5.0)
    assert r[1]['path_p2'] == 'd' and r[0]['path_p2'] is None
