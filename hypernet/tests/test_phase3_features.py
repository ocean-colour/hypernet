"""Tests for the feature-preservation measures (:mod:`hypernet.wiggles.phase3_features`)."""
import numpy as np
import pytest

from hypernet.wiggles import phase3_features as pf

W = np.arange(392.0, 988.0, 0.49)


def test_height_ignores_a_sloping_background():
    peak = 1e-3 * np.exp(-0.5 * ((W - 682) / 8) ** 2)
    h = pf.height(W, peak)
    assert 0.8e-3 < h < 1e-3
    assert pf.height(W, peak + 0.02 - 2e-5 * (W - 600)) == pytest.approx(h, rel=0.02)
    assert pf.height(W, 0.02 - 2e-5 * (W - 600)) == pytest.approx(0.0, abs=1e-12)


def test_shoulder_is_the_log_ratio_and_undefined_for_negative_rho():
    rho = np.where(W < 595, 0.02, 0.01)
    assert pf.shoulder(W, rho, '600') == pytest.approx(np.log(2))
    assert pf.shoulder(W, 3 * rho, '600') == pytest.approx(np.log(2))
    assert np.isnan(pf.shoulder(W, rho - 0.015, '600'))


def test_smoothing_the_peak_would_be_seen():
    rho = 0.005 + 1e-3 * np.exp(-0.5 * ((W - 682) / 8) ** 2)
    k = np.ones(41) / 41                                # a 20 nm boxcar
    a, b = pf.features(W, rho), pf.features(W, np.convolve(rho, k, 'same'))
    assert b['height'] / a['height'] < 0.9
    assert b['d2_peak_free_h5'] / a['d2_peak_free_h5'] < 0.9
