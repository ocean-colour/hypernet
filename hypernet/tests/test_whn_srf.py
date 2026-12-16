"""Tests for the per-sequence SRF glue (:mod:`hypernet.whn_srf`) and the
reference spectrum (:mod:`hypernet.refspec`).

Tier 2 only: ``@needs_veit`` reads Kevin's VEIT sample, ``@needs_hsrs`` the
TSIS-1 HSRS file in ``$OS_COLOR/hypernet/ref``; both skip when absent.  The
VEIT test stands in for task 10's "one delivered sequence fits without
error" until the delivery arrives.

Run from the repository root::

    pytest -q hypernet/tests/test_whn_srf.py
"""

import numpy as np
import pytest

from hypernet import refspec, whn_srf
from hypernet import whn_l1a as wl


def _veit():
    try:
        f = wl.sequence_files(site='VEIT', seq_time='20260604T0845')
        return f if 'L1A_IRR' in f and 'L1A_RAD' in f else None
    except Exception:
        return None


needs_veit = pytest.mark.skipif(_veit() is None, reason='requires the VEIT sample')
needs_hsrs = pytest.mark.skipif(not refspec.hsrs_available(),
                                reason='requires the TSIS-1 HSRS file')


@needs_hsrs
def test_hsrs_checksum_and_frames():
    assert refspec.fetch_hsrs(verify=True) == refspec.hsrs_path()
    wv, fv = refspec.load_hsrs(655, 658, frame='vac')
    wa, fa = refspec.load_hsrs(655, 658, frame='air')
    # H alpha: the minimum sits at 656.46 nm (vacuum) and 656.28 nm (air)
    assert wv[np.argmin(fv)] == pytest.approx(656.46, abs=0.02)
    assert wa[np.argmin(fa)] == pytest.approx(656.28, abs=0.02)


@needs_veit
@needs_hsrs
def test_fit_sequence_veit():
    res = whn_srf.fit_files(_veit(), veil=False)
    assert res['meta']['system_id'] == 'HYPSTAR_122304'
    assert set(res['lines']['channel']) == {'E', 'Ld', 'Lu'}
    methods = {(m.meta['method'], m.channel) for m in res['models']}
    assert methods == {(a, c) for a in ('empirical', 'template') for c in ('E', 'Ld', 'Lu')}
    tm = {m.channel: m for m in res['models'] if m.meta['method'] == 'template'}
    # the template SRF: E ~2.2-2.4 nm, Ld wider by ~0.5 nm in the blue (task 3b)
    assert 2.0 < tm['E'].fwhm(450) < 2.6
    assert 0.3 < tm['Ld'].fwhm(450) - tm['E'].fwhm(450) < 0.8
    assert res['template']['ok'].mean() > 0.8
    tab = whn_srf.models_table(res['models'])
    assert len(tab) == 6 and tab['fwhm_450'].notna().all()


@needs_hsrs
def test_fit_sequence_full_synthetic():
    """A super-Gaussian E (2.3 nm, p = 2.8) and a Gaussian L (2.7 nm) on the
    122304 grids with scan-to-scan gain changes: the right shape recovers the
    width, and p is recovered."""
    from hypernet import labcal, srf
    rng = np.random.default_rng(1)
    ref = whn_srf.load_reference()
    p, n = 2.8, 6

    def scans(w, fwhm, shape, par):
        sig = fwhm / srf.FWHM_PER_SIGMA  # for either shape
        y = np.ones(w.size)
        m = (w > 370) & (w < 900)
        y[m] = srf.convolve_kernel(ref[0], ref[1], w[m], sig, shape, par)
        gain = 1 + 0.01 * rng.standard_normal(n)
        return y[:, None] * gain * (1 + 1e-3 * rng.standard_normal((w.size, n)))
    wE, wL = labcal.grid_for('122304', 'E'), labcal.grid_for('122304', 'L')
    L = scans(wL, 2.7, 'gauss', None)
    irr = dict(wave=wE, scans=scans(wE, 2.3, 'supergauss', p), sza=np.array([40.]),
               meta=dict(system_id='HYPSTAR_122304'))
    rad = dict(wave=wL, Ld=dict(scans=L), Lu=dict(scans=L), meta={})
    r = whn_srf.fit_sequence_full(irr, rad, p, ref=ref)
    m = r['models'].set_index(['channel', 'method'])
    assert m.loc[('E', 'template_sg_lab'), 'fwhm_600'] == pytest.approx(2.3, abs=0.03)
    assert m.loc[('E', 'template_sg_free'), 'shape_par'] == pytest.approx(p, abs=0.25)
    assert m.loc[('E', 'template'), 'fwhm_600'] < 2.2  # a Gaussian reads narrow
    assert m.loc[('Ld', 'template'), 'fwhm_600'] == pytest.approx(2.7, abs=0.03)
    assert abs(r['scale'].set_index('channel').loc['E', 'shift_raw']) < 0.02
    g = r['template'].groupby(['channel', 'fit'])['chi2_nu'].median()
    # errors from n = 6 scans: a perfect model has E[chi2_nu] = (n-1)/(n-3) = 5/3
    assert 1.0 < g['E', 'sg_lab'] < 1.9 and 1.0 < g['Ld', 'gauss'] < 1.9


@needs_veit
@needs_hsrs
def test_fit_one_delivered_sequence():
    """The batch worker on a delivered sequence: keys, variants, no error."""
    from hypernet.wiggles import phase0b_fit_all as fa
    f = _veit()
    r = dict(L1A_IRR=f['L1A_IRR'], L1A_RAD=f['L1A_RAD'], system_id='HYPSTAR_122304',
             cal_period='2024-11-08/2024-11-12', site_code='VEIT',
             sequence_time='20260604T0845', split='none', status='extra')
    st, res = fa.fit_one(r)
    assert st['fit_status'] == 'ok'
    assert len(res['models']) == 12 and (res['models']['split'] == 'none').all()
    assert set(fa.KEYS) - {'status'} <= set(res['template'])
    # the Gaussian variant is fit_sequence's template fit
    t = whn_srf.fit_files(f, veil=False, empirical=False)['template']
    g = res['template'].query("fit == 'gauss'")
    np.testing.assert_allclose(g['fwhm'], t['fwhm'], rtol=1e-9)
