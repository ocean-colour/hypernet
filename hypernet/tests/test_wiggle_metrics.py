"""Tests for the wiggle metrics (:mod:`hypernet.wiggle_metrics`) on synthetic spectra."""
import numpy as np
import pandas as pd
import pytest

from hypernet import wiggle_metrics as wm

W = np.arange(392.0, 988.0, 0.49)


def test_second_difference_of_a_parabola_and_the_edges():
    y = 3e-4 * (W - 600.0) ** 2 + 0.2 * W + 5.0
    for h in (1.0, 5.0):
        d = wm.second_difference(W, y, h)
        bad = (W - h < W[0]) | (W + h > W[-1])
        assert np.isnan(d[bad]).all() and bad.any()
        # y is taken as linear between pixels: an error of at most 2 * c * dw^2 / 4 / h^2
        np.testing.assert_allclose(d[~bad], 6e-4, atol=2 * 3e-4 * 0.49 ** 2 / 4 / h ** 2 + 1e-12)
        assert np.isfinite(wm.second_difference(W, y, h, edges='hold')).all()
    with pytest.raises(ValueError):
        wm.second_difference(W, y, edges='wrap')


def test_a_flat_offset_does_not_change_it():
    y = 0.01 + 1e-3 * np.sin(W)
    np.testing.assert_allclose(wm.second_difference(W, y - 0.004), wm.second_difference(W, y),
                               atol=1e-14)


def test_masks():
    m = wm.line_mask(W, ['H beta', 600.0])
    assert np.array_equal(m, (np.abs(W - 486.13) <= 5) | (np.abs(W - 600) <= 5))
    r = wm.region_mask(W, [(700.0, 745.0)], pad=2.0)
    assert W[r].min() >= 698 and W[r].max() <= 747 and r.sum() == ((W >= 698) & (W <= 747)).sum()


def test_gate_masks_are_disjoint_and_leave_out_the_water_and_o2_regions():
    g = wm.gate_masks(W)
    assert not (g['solar'] & g['away']).any() and not (g['cahk'] & g['away']).any()
    out = wm.region_mask(W, wm.EXCLUDED, wm.PAD)
    for m in g.values():
        assert m.any() and not (m & out).any()
    for n in wm.SOLAR5:                     # no solar line loses pixels to an excluded region
        assert (wm.line_mask(W, [n]) & ~g['solar']).sum() == 0
    assert W[g['away']].min() > 401.85 and W[g['away']].max() <= 900


def test_the_o2_regions_are_those_of_the_product():
    from hypernet.wiggles.l1a_shape import BANDS
    assert sorted(wm.O2_REGIONS) == sorted(BANDS.values())


def test_rms_in_out():
    d2 = np.where(wm.line_mask(W, ['Mg b']), 5.0, 3.0)
    d2[0] = np.nan
    g = wm.line_mask(W, ['Mg b'])
    assert wm.rms_in_out(d2, g, ~g) == pytest.approx((5.0, 3.0, 4.0))
    assert wm.rms_in_out(d2, ~g, g)[2] == 0.0           # no excess: 0, not NaN
    assert np.isnan(wm.rms([np.nan]))


def test_corr_with_ed_finds_a_wiggle_made_by_ed():
    line = sum(a * np.exp(-0.5 * ((W - wm.LINES10[n]) / 1.2) ** 2)
               for n, a in (('G band', 0.2), ('H beta', 0.13), ('Mg b', 0.1)))
    ed = 1.0 - line
    made_by_ed = wm.second_difference(W, 0.01 / (1 - 0.1 * line))     # rho too high in a line
    assert wm.corr_with_ed(W, made_by_ed, ed) < -0.95
    rng = np.random.default_rng(0)
    assert abs(wm.corr_with_ed(W, rng.normal(size=W.size), ed)) < 0.15


def test_reductions_are_relative_to_linear_and_undefined_without_an_excess():
    from hypernet.wiggles.phase3_metrics import reductions
    b = dict(site_code='X', h=1.0, excess_cahk=1.0, rms_away=2.0)
    df = reductions(pd.DataFrame([
        dict(b, sequence_time='a', method='linear', excess_solar=4.0),
        dict(b, sequence_time='a', method='srf', excess_solar=1.0),
        dict(b, sequence_time='b', method='linear', excess_solar=0.0),
        dict(b, sequence_time='b', method='srf', excess_solar=1.0)]))
    np.testing.assert_allclose(df['red_excess_solar'], [0.0, 0.75, np.nan, np.nan])
    np.testing.assert_allclose(df['red_rms_away'], 0.0)


def test_the_gate_prediction_interpolates_in_dfwhm():
    from hypernet.wiggles.phase3_prediction import at_dfwhm
    p = pd.DataFrame(dict(scenario='realistic', method='srf', line='solar', h=1.0,
                          dfwhm=[0.0, 0.4, 0.5], reduction=[0.0, 0.6, 0.7]))
    assert at_dfwhm(p, 0.45, 'realistic', 'srf', 'solar', 'reduction') == pytest.approx(0.65)
    assert at_dfwhm(p, -0.1, 'realistic', 'srf', 'solar', 'reduction') == 0.0


def test_gate_masks_window_argument():
    """Tech-note edits, prompt 3: the window is an argument; its default is gate G3's 5 nm."""
    w = np.arange(392.0, 988.0, 0.49)
    g0, g5 = wm.gate_masks(w), wm.gate_masks(w, 5.0)
    for k in g0:
        np.testing.assert_array_equal(g0[k], g5[k])
    g3, g8 = wm.gate_masks(w, 3.0), wm.gate_masks(w, 8.0)
    assert g3['solar'].sum() < g5['solar'].sum() < g8['solar'].sum()
    assert g3['away'].sum() > g5['away'].sum() > g8['away'].sum()
    for g in (g3, g8):
        assert not (g['solar'] & g['away']).any()
    near = np.abs(w - wm.LINES10['H alpha'])
    assert g8['solar'][(near > 5.0) & (near <= 8.0)].all() and not g5['solar'][(near > 5.1) & (near <= 8.0)].any()
