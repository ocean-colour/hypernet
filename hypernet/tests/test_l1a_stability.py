"""Tests for the L1A parts of :mod:`hypernet.wiggles.phase0b_stability`.

Run from the repository root: ``pytest -q hypernet/tests/test_l1a_stability.py``.
"""
import numpy as np
import pandas as pd
import pytest

from hypernet import refspec, srf, srfcal, whn_l1a, whn_srf
from hypernet.wiggles import phase0b_stability as stab


def _windows(n_seq=12, shift=None, sd=0.02, seed=0):
    """Synthetic window table: one instrument, Ld, a width per window and sequence."""
    rng = np.random.default_rng(seed)
    lam = np.arange(395., 876., 20.)
    rows = []
    for k in range(n_seq):
        sky = 'cloudy' if k >= n_seq // 2 else 'clear'
        rows.append(pd.DataFrame(dict(
            name=['%d' % x for x in lam], lam_center=lam, lam_air=lam, channel='Ld',
            fwhm=2.6 + 1e-4 * (lam - 600) + sd * rng.standard_normal(lam.size) +
            (shift if shift and sky == 'cloudy' else 0.), dlam=0., ok=True, sky=sky,
            fit='gauss', system_id='I', cal_period='a/b', site_code='S',
            sequence_time='2024%02d01T1200' % (k + 1))))
    return pd.concat(rows, ignore_index=True)


def test_anomaly_recovers_a_sky_shift_and_resists_a_bad_window():
    t = _windows(shift=-0.05)
    t.loc[3, 'fwhm'] = 9.0          # one bad window in the first sequence
    a = stab.anomaly(t, stab.SEQ + ['channel', 'sky'])
    m = a.groupby('sky')['anom'].mean()
    assert m['clear'] == pytest.approx(0, abs=0.01)
    assert m['cloudy'] == pytest.approx(-0.05, abs=0.01)
    assert a['anom'].abs().max() < 0.08


def test_equal_weight_quadratic():
    w = stab.equal_weight(_windows(sd=0.), stab.SEQ + ['channel'])
    assert np.allclose(w['fwhm_600'], 2.6) and np.allclose(w['fwhm_400'], 2.58)


@pytest.mark.skipif(not refspec.hsrs_available(), reason='requires the TSIS-1 HSRS file')
def test_low_blue_matches_calibrate_srf():
    """The criteria rebuilt from stored fits are ``calibrate_srf``'s own."""
    try:
        f = whn_l1a.sequence_files(site='VEIT', seq_time='20260604T0845')
        irr = whn_l1a.load_l1a_irr(f['L1A_IRR'])
    except Exception:
        pytest.skip('requires the VEIT sample')
    mean, e, _ = srf.scan_errors(irr['scans'], flatten_px=whn_srf.FLATTEN_PX)
    m, fits = srfcal.calibrate_srf(irr['wave'], mean, err=e, return_fits=True)
    key = dict(site_code='VEIT', sequence_time='20260604T0845', sky='clear',
               system_id='I', cal_period='a/b')
    tab = whn_srf.models_table([m]).drop(columns=['n_blue', 'fwhm_err_blue']).assign(method='template', snr_blue=m.meta['blue_snr'], **key)
    out = stab.low_blue(tab, fits.assign(channel='E', **key), stab.SEQ).iloc[0]
    assert out['fwhm_err_blue'] == pytest.approx(m.meta['fwhm_err_blue'], rel=1e-9)
    assert out['fwhm_410'] == pytest.approx(float(m.fwhm(410.)), rel=1e-9)
    assert out['n_blue'] == m.meta['n_blue']
    assert out['flag'] == ('low_blue_signal' in m.meta['flags'])
