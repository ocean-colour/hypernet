"""Tests for :mod:`hypernet.new_instrument`, on simulated L1A files (no measured spectra)."""
import os
import re

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from hypernet import new_instrument as ni
from hypernet import refspec, srf, srfcal, srftable
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF

INST, DATE = 'HYPSTAR_999999', '2026-05-01'
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
needs_hsrs = pytest.mark.skipif(not refspec.hsrs_available(), reason='requires the HSRS file')


def _write(path, wave, name, scans, vza):
    n = scans.shape[1]
    one = np.ones(n)
    ds = xr.Dataset(
        {name: (('wavelength', 'scan'), scans), 'bandwidth': ('wavelength', 0 * wave + 3.0),
         'solar_zenith_angle': ('scan', 40.0 * one), 'viewing_zenith_angle': ('scan', vza),
         'acquisition_time': ('scan', (1780000000 + np.arange(n)).astype('int64')),
         'series_id': ('scan', np.asarray(vza, int))},
        coords={'wavelength': wave},
        attrs=dict(system_id=INST, sequence_id=os.path.basename(path)[25:38],
                   instrument_calibration_date_irr=DATE, instrument_calibration_date_rad=DATE))
    ds.to_netcdf(path)


@pytest.fixture(scope='module')
def delivery(tmp_path_factory):
    """Three clear sequences and a cloudy one of an instrument with a 2.3 nm E channel whose
    wavelengths are 0.05 nm off, and a 2.8 nm L channel."""
    d = tmp_path_factory.mktemp('l1a')
    g = np.load(os.path.join(os.path.dirname(srftable.table_path()), 'hypstar_grids.npz'))
    wE, wL = (g['grid_%s_122304' % c] for c in 'EL')
    wE, wL = (w[(w > 380) & (w < 895)] for w in (wE, wL))
    lam, f = srfcal.default_reference()
    pat = srfcal.load_window_pattern()                  # every real HYPSTAR has it
    pat = lambda w, p=pat: np.interp(w, sorted(p), [p[k] for k in sorted(p)])  # noqa: E731
    E = srf.convolve_to_grid(lam, f, wE + 0.05 + pat(wE), 2.3)
    L = srf.convolve_to_grid(lam, f, wL + pat(wL), 2.8)
    rng = np.random.default_rng(5)
    for k, sky in enumerate((0.02, 0.02, 0.02, 0.3)):
        t = '20260601T%02d00' % (9 + k)
        name = str(d / ('HYPERNETS_W_TEST_L1A_%%s_%s_20260602T0000_v2.1.nc' % t))
        noise = lambda w, n: 1 + 2e-3 * rng.standard_normal((w.size, n))  # noqa: E731
        _write(name % 'IRR', wE, 'irradiance', E[:, None] * noise(wE, 6), np.full(6, 180.0))
        vza = np.r_[np.full(6, 140.0), np.full(6, 40.0)]
        _write(name % 'RAD', wL, 'radiance', L[:, None] * noise(wL, 12) *
               np.where(vza > 90, sky, 0.005), vza)
    return str(d)


@needs_hsrs
def test_a_new_instrument_from_files_to_ed(delivery, tmp_path, capsys):
    out = str(tmp_path / 'table.csv')
    ni.main([delivery, '--output', out])
    said = capsys.readouterr().out
    assert 'sky overcast' in said and '3 clear sequences' in said and 'method srf' in said
    assert 'CHECK: only 3 clear sequences' in said
    t = srftable.load_srf_table(out)
    assert len(t) == len(srftable.load_srf_table()) + 2
    sE, sL = (srftable.srf_for(INST, c, '2026-06-01', t) for c in ('E', 'Ld'))
    assert sE.fwhm(550.0) == pytest.approx(2.3, abs=0.03)
    assert sL.fwhm(550.0) == pytest.approx(2.8, abs=0.03)
    for c, want in (('E', 0.05), ('Ld', 0.0)):
        sc = srftable.scale_for(INST, c, '2026-06-01', t)
        assert sc['shift'] == pytest.approx(want, abs=0.015)
        assert sc['stretch'] == pytest.approx(0.0, abs=0.015)
    # and the snippet takes it
    wE, wL = np.arange(395.0, 700.0, 0.5), np.arange(400.0, 690.0, 0.5) + 0.2
    lam, f = srfcal.default_reference()
    mf = InterpolationWavSRF()
    mf.setup(40.0, 'w', wE, INST, '2026-06-01', table=t, emod=(lam, f))
    assert mf.method == 'srf'
    assert np.isfinite(mf.meas_function(wL, wE, srf.convolve_to_grid(lam, f, wE, 2.3))).all()
    with pytest.raises(KeyError):
        mf.setup(40.0, 'w', wE, INST, '2026-04-30', table=t)
    # the shipped instruments are as before
    for c in ('E', 'Ld'):
        a, b = (srftable.srf_for('HYPSTAR_122304', c, '2026-01-01', x) for x in (t, None))
        np.testing.assert_allclose(a.coeffs, b.coeffs, rtol=1e-12)
        assert a.shape == b.shape


def _fit(seq='a', sky='clear', inst=INST, w=(2.3, 2.8)):
    lam = np.array([0.5 * sum(x) for x in srf.template_windows()])
    t = pd.concat([pd.DataFrame(dict(lam_center=lam, fwhm=v, dlam=0.0, ok=True, channel=c,
                                     fit='gauss', sequence=seq)) for c, v in zip(ni.CHANNELS, w)])
    s = dict(shift=0.01, stretch=0.0, ok=True)
    return dict(instrument=inst, cal_date_irr=DATE, cal_date_rad=DATE, sequence=seq, sky=sky,
                windows=t, scales={c: dict(s) for c in ni.CHANNELS})


def test_the_rules():
    rows = ni.build_rows([_fit(s) for s in 'abcde'])
    assert list(rows['method']) == ['srf', 'srf'] and ni.warnings_for(rows) == []
    assert (ni.build_rows([_fit(s, w=(2.7, 2.8)) for s in 'abcde'])['method'] == 'linear').all()
    with pytest.raises(ValueError, match='2 clear sequences of 3'):
        ni.build_rows([_fit('a'), _fit('b'), _fit('c', sky='cloudy')])
    with pytest.raises(ValueError, match='one instrument'):
        ni.build_rows([_fit('a'), _fit('b'), _fit('c', inst='HYPSTAR_1')])
    noisy = [_fit(s, w=(2.65 + x, 2.8)) for s, x in zip('abcde', (-.1, -.05, 0, .05, .1))]
    assert any('too close' in w for w in ni.warnings_for(ni.build_rows(noisy)))


def test_adding_twice_replaces():
    n = len(srftable.load_srf_table())
    t = ni.add_rows(ni.build_rows([_fit(s) for s in 'abc']))
    u = ni.add_rows(ni.build_rows([_fit(s, w=(2.4, 2.8)) for s in 'abc']), t)
    assert len(t) == len(u) == n + 2 == len(srftable.load_srf_table()) + 2
    assert srftable.srf_for(INST, 'E', DATE, u).fwhm(550.0) == pytest.approx(2.4)


def test_the_shipped_table_is_not_overwritten(tmp_path):
    with pytest.raises(SystemExit):
        ni.main([str(tmp_path), '--output', srftable.table_path()])


def test_the_check_reproduces_the_shipped_table():
    """The committed check, and the numbers the docs page takes from it."""
    c = pd.read_csv(os.path.join(ROOT, 'hypernet', 'wiggles', 'new_instrument_check.csv'))
    assert len(c) == 9 and c['same_method'].all()
    assert c[['max_diff_fwhm_E', 'max_diff_fwhm_L', 'max_diff_scale']].max().max() < 0.005
    with open(os.path.join(ROOT, 'docs', 'wiggles_interpolate.md'), encoding='utf-8') as fh:
        page = ' '.join(fh.read().split())
    assert 'within 0.005 nm' in page
    for n in (3, 5):
        x = re.search(r'\| %d \| (\d+) %% \| ([\d.]+)–([\d.]+) nm \|' % n, page)
        assert int(x.group(1)) == int(100 * c['same_method_%d' % n].min())          # rounded down: "at least"
        assert float(x.group(2)) == round(c['sd_delta_fwhm_%d' % n].min(), 2)
        assert float(x.group(3)) == round(c['sd_delta_fwhm_%d' % n].max(), 2)
    assert 'only 49 to 63 % of the gain remained' in page    # the note, section 5
    with open(os.path.join(ROOT, 'reports', 'wiggles_technical_note.md'), encoding='utf-8') as fh:
        assert '49 to 63 % of the gain remains' in ' '.join(fh.read().split())
    g = re.search(r'changed Ed by ([\d.]+) to ([\d.]+) %', page)
    assert float(g.group(1)) == round(c['gauss_rms_pct'].min(), 1)
    assert float(g.group(2)) == round(c['gauss_rms_pct'].max(), 1)
