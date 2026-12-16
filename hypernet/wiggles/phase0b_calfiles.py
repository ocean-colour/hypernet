"""What the public HYPSTAR calibration files (v2.1) hold (L1A prompts task 6; refreshed
from Phase 0b task 13).

``--fetch`` downloads the 14 files ``HYPERNETS_CAL_HYPSTAR_<sn>_{RAD,IRR}_v2.1.nc`` from
the public repository HYPERNETS/hypernets_processor at commit :data:`COMMIT` to
``$OS_COLOR/WATERHYPERNET/cal_v2.1/``.  The request names only the public path.  The
SHA-256 of each file is in :data:`SHA256` and is checked on every run.

1. **Contents** (``phase0_calfiles_variables.csv``): every variable; anything SRF-like by
   name; the attributes on resolution.
2. **Wavelengths** (``phase0_calfiles.csv``): the coefficients of each wavelength date
   against ``lab_wl_coefs.csv`` (as float32, the precision of the file), and the file's
   ``wavelength`` and ``wavpix`` against ``labcal.grid_for``, which the delivery matches.
3. **Dates** (``phase0_calfiles_dates.csv``): the calibration dates in the files against
   those of the delivered sequences.
4. **The recalibration jumps in FWHM_E** (``phase0_calfiles_jump.csv``): what each known
   input could do to a fitted width.  A synthetic E (HSRS seen with a 2.3 nm SRF, no
   noise) is altered and refitted as in task 3, and the median change over the windows in
   390-880 nm is compared with the measured jumps (``phase0_stability_pairs_windows.csv``):

   ``sd_windows`` and ``sd_dlam`` are the sd over the windows of the change of width and of
   centroid: what it would add to a per-window pattern (task 7).

   - *gains*: multiplied by the ratio of successive calibrations' gains.  Only 120242's
     file holds more than one calibration, so its pairs stand in for the others;
   - *nonlinearity*: corrected with the file's polynomial or not at all, at a peak signal
     of 20000 or 40000 counts (an upper limit: an omitted correction, not a revised one);
   - *dispersion*: FWHM x the change of nm per pixel between the lab epochs;
   - *lab SRF*: the change of the lamp-line FWHM between the lab epochs.

Run from the repository root::

    python -m hypernet.wiggles.phase0b_calfiles [--fetch]
"""
import argparse
import hashlib
import os
import re
import urllib.request

import numpy as np
import pandas as pd
import xarray as xr

from hypernet import labcal, srf, whn_srf
from hypernet.wiggles import OUT, WIGGLES_DIR

COMMIT = '9a12819a3ffb224de9e5f761b1217d130fa69f83'
URL = ('https://raw.githubusercontent.com/HYPERNETS/hypernets_processor/%s/hypernets_processor/'
       'calibration/calibration_files/HYPSTAR_cal/hypstar_%s/%s')
CALDIR = os.path.join(os.getenv('OS_COLOR', '.'), 'WATERHYPERNET', 'cal_v2.1')
SNS = ('120242', '121222', '121231', '122302', '122303', '122304', '122305')
SRF_LIKE = re.compile(r'bandwidth|fwhm|srf|slit|lsf|spectral_response|resolution|line_spread|'
                      r'stray', re.I)
#: nm; the files' ``wavelength`` is rounded to 0.01 nm.
ROUNDED = 0.006
#: SHA-256 of each file as downloaded on 2026-12-15 (git blob hashes checked then too).
SHA256 = {
    'HYPERNETS_CAL_HYPSTAR_120242_RAD_v2.1.nc':
        '5b5be1db521faba872a2b10a348193459c00a25dbbbb3fc8089421bd0cd40be3',
    'HYPERNETS_CAL_HYPSTAR_120242_IRR_v2.1.nc':
        '42880efa8cdf3e34126f33b28db5fc871125cc965998233288d233828cbc9baf',
    'HYPERNETS_CAL_HYPSTAR_121222_RAD_v2.1.nc':
        '275044c3b3615a52ee2c704bc1253104c9213e71c926bbcfafd1bd14c7db2eb2',
    'HYPERNETS_CAL_HYPSTAR_121222_IRR_v2.1.nc':
        '907d4ce37ce12147216a6f9e79b1fa117adfe0c83186992cd217943a27cad077',
    'HYPERNETS_CAL_HYPSTAR_121231_RAD_v2.1.nc':
        'a44288d48e6a85c08efb2fa34988dcd9c2ddad8b937254a644ce01dd03125c07',
    'HYPERNETS_CAL_HYPSTAR_121231_IRR_v2.1.nc':
        '2e4ea427a57cdd5278f308c8fae5f617e6a33ddb2fff07691798728c1fee5412',
    'HYPERNETS_CAL_HYPSTAR_122302_RAD_v2.1.nc':
        'ff02f38f9a1b297b89e29db74884266b099fdf8a82db5949d5bff8f4d406f1f6',
    'HYPERNETS_CAL_HYPSTAR_122302_IRR_v2.1.nc':
        '2861aee948cd82701e56369f0a467aebfa4181102b746b3e1c219fa78f3fe5f7',
    'HYPERNETS_CAL_HYPSTAR_122303_RAD_v2.1.nc':
        '88b8eeeb5aae329103279b694df70a9ad32057d84d8807c2a3c089881ad4b510',
    'HYPERNETS_CAL_HYPSTAR_122303_IRR_v2.1.nc':
        '83cd604258d4ebd701d0f856f6176eb9244e470afd605db238bbbdeafaffffec',
    'HYPERNETS_CAL_HYPSTAR_122304_RAD_v2.1.nc':
        '9b29ce5fb26f9e79969fae0cb1d63096df5eefe59e44594e60d40dea45806151',
    'HYPERNETS_CAL_HYPSTAR_122304_IRR_v2.1.nc':
        '0334745a42aa8cee0a1ce63032cbd85d81cb08b1286e71505a7a6362031d10b2',
    'HYPERNETS_CAL_HYPSTAR_122305_RAD_v2.1.nc':
        '345db43e53f89f63acb543eb29a09cae3043e0ca52f5672fd3d331094b96b6d6',
    'HYPERNETS_CAL_HYPSTAR_122305_IRR_v2.1.nc':
        '900a3d06a42a020d058b90deb0b4b14eaba33a4b25a6ab9a3145461d82e7dcbe',
}


def name(sn, kind):
    return 'HYPERNETS_CAL_HYPSTAR_%s_%s_v2.1.nc' % (sn, kind)


def files():
    return [(sn, k, os.path.join(CALDIR, name(sn, k))) for sn in SNS for k in ('RAD', 'IRR')]


def sha256(path):
    with open(path, 'rb') as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def fetch():
    os.makedirs(CALDIR, exist_ok=True)
    for sn, k, p in files():
        if os.path.exists(p):
            continue
        req = urllib.request.Request(URL % (COMMIT, sn, name(sn, k)),
                                     headers={'User-Agent': 'python-urllib'})
        with urllib.request.urlopen(req, timeout=120) as r, open(p, 'wb') as fh:
            fh.write(r.read())


def _date(s):
    return pd.to_datetime(str(s), format='%y%m%dT%H%M%S')


def inspect(sn, kind, path, lab):
    """``(variable rows, wavelength-date rows, calibration dates, gains)`` of one file."""
    ch = 'E' if kind == 'IRR' else 'L'
    with xr.open_dataset(path) as ds:
        var = [dict(cal=name(sn, kind), variable=v, dims=','.join(ds[v].dims),
                    shape=str(ds[v].shape), dtype=str(ds[v].dtype),
                    units=ds[v].attrs.get('units'), long_name=ds[v].attrs.get('long_name'),
                    srf_like=bool(SRF_LIKE.search(v + str(ds[v].attrs.get('long_name', '')))))
               for v in ds.variables]
        var += [dict(cal=name(sn, kind), variable='attribute ' + k, long_name=str(a),
                     srf_like=True) for k, a in ds.attrs.items() if SRF_LIKE.search(k + str(a))]
        w = ds['wavelength'].values.astype(float)
        px = ds['wavpix'].values
        grid, gpx = labcal.grid_for(sn, ch, return_px=True)
        rows = []
        for d, c in zip(ds['wavdates'].values, ds['wavelength_coefficients'].values):
            g = lab[(lab['sn'] == sn) & (lab['channel'] == ch)]
            m = [r['epoch'] for _, r in g.iterrows() if np.array_equal(
                r[['c0', 'c1', 'c2', 'c3', 'c4']].values.astype('float32'), c.astype('float32'))]
            dg = np.abs(labcal.poly(np.asarray(c, float), gpx) - w).max() \
                if gpx.size == w.size else np.nan
            rows.append(dict(instrument='HYPSTAR_' + sn, channel=ch, wav_date=_date(d).date(),
                             n_px=w.size, lab_epoch_match=','.join(m),
                             file_wavelength_from_this=bool(dg < ROUNDED),
                             wavelength_minus_poly=dg))
        same = grid.size == w.size
        for r in rows:
            r.update(processor_epoch=labcal.PROCESSOR_EPOCH['%s' % sn]['epoch'],
                     wavelength_vs_grid_for=float(np.abs(w - grid).max()) if same else np.nan,
                     wavpix_vs_grid_for=int(np.abs(px[-1].astype(int) - gpx).max()) if same else -1)
        cal = [_date(d) for d in ds['calibrationdates'].values]
        non = [(_date(d), c) for d, c in zip(ds['nonlineardates'].values,
                                             ds['non_linearity_coefficients'].values)]
        gains = ds['gains'].values.astype(float)
    return var, rows, cal, dict(w=w, dates=cal, gains=gains, nonlin=non)


def dates_table(cal):
    """Delivered calibration dates against those in the files."""
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    rows = []
    for (inst, per), g in idx.groupby(['system_id', 'cal_period']):
        for k, d, col in (('RAD', per.split('/')[0], 'cal_file_rad_bug'),
                          ('IRR', per.split('/')[1], 'cal_file_irr')):
            c = cal[inst[-6:], k]
            rows.append(dict(instrument=inst, kind=k, delivered_date=d, n_sequences=len(g),
                             in_v2p1=pd.Timestamp(d).date() in [x.date() for x in c],
                             latest_in_v2p1=max(c).date(), n_dates_v2p1=len(c)))
    return pd.DataFrame(rows)


def _width_change(w, y, y0, ref):
    """Median over the windows of the FWHM change (Gaussian template), and its blue part."""
    a, b = (srf.fit_template_windows(w, v, ref[0], ref[1], veil=False) for v in (y, y0))
    ok = a['ok'] & b['ok']
    d = (a['fwhm'] - b['fwhm'])[ok]
    c = (a['dlam'] - b['dlam'])[ok]
    return float(d.median()), float(d.std()), int(ok.sum()), float(c.std())


def jump_tests(cal):
    ref = whn_srf.load_reference('air')
    lab = labcal.load_lab_srf()
    rows = []
    sig = 2.3 / srf.FWHM_PER_SIGMA

    def synth(w):
        y = np.full(w.size, np.nan)
        m = (w > 380) & (w < 890)
        y[m] = srf.convolve_gaussian(ref[0], ref[1], w[m], sig)
        return y
    # gains: successive calibrations of 120242 E
    g = cal['120242', 'IRR']
    y0 = synth(g['w'])
    uniq = [i for i in range(len(g['dates'])) if i == 0 or
            not np.array_equal(g['gains'][i], g['gains'][i - 1])]
    for i, j in zip(uniq[:-1], uniq[1:]):
        r = g['gains'][j] / g['gains'][i]
        b = (g['w'] > 400) & (g['w'] < 880)
        s = pd.Series(r).rolling(21, center=True).median().values
        d, sd, n, sc = _width_change(g['w'], y0 * r, y0, ref)
        rows.append(dict(test='gains', case='120242 E, %s -> %s' % tuple(
            g['dates'][q].strftime('%Y-%m-%d %Hh') for q in (i, j)),
                         d_fwhm=d, sd_windows=sd, n=n, sd_dlam=sc,
            note='gain ratio %.3f, fine structure rms %.1e' % (
                np.nanmedian(r[b]), np.nanstd((r / s)[b]))))
    # nonlinearity: 122304 E, counts = E / gain scaled to a peak
    for sn in ('122304', '121222'):
        g = cal[sn, 'IRR']
        y0 = synth(g['w'])
        shape = y0 / g['gains'][-1]
        c = g['nonlin'][-1][1]
        for peak in (20000., 40000.):
            dn = shape / np.nanmax(shape) * peak
            p = np.polynomial.polynomial.polyval(dn, c)
            d, sd, n, sc = _width_change(g['w'], y0 * p, y0, ref)
            rows.append(dict(test='nonlinearity omitted', case='%s E, peak %d counts' % (sn, peak),
                             d_fwhm=d, sd_windows=sd, n=n, sd_dlam=sc, note='correction %.4f-%.4f' % (
                                 np.nanmin(p), np.nanmax(p))))
    # 122304's two lab epochs
    for ch in ('E', 'L'):
        lam, px = labcal.grid_for('122304', ch, '2023_01', return_px=True)
        r = labcal.dpoly(labcal.coefs('122304', ch, '2024_09'), px) / \
            labcal.dpoly(labcal.coefs('122304', ch, '2023_01'), px)
        b = (lam > 390) & (lam < 880)
        rows.append(dict(test='dispersion', case='122304 %s, lab 2023_01 -> 2024_09' % ch,
                         d_fwhm=2.3 * float(np.median(r[b]) - 1), sd_windows=2.3 * float(
                             np.std(r[b])), n=int(b.sum()), note='nm per pixel'))
        t = lab[(lab['sn'] == '122304') & (lab['channel'] == ch) & ~lab['low_snr'] &
                ~lab['blend'] & lab['lam_ref'].between(390, 890)]
        for col in ('lab_fwhm', 'fwhm_sg'):
            q = t.pivot_table(index='lam_ref', columns='epoch', values=col)
            q = (q['2024_09'] - q['2023_01']).dropna()
            h = q[q.index < 550]
            rows.append(dict(test='lab SRF', case='122304 %s, %s, 2023_01 -> 2024_09' % (ch, col),
                             d_fwhm=float(q.median()), sd_windows=float(q.std()), n=len(q),
                             note='Hg lines below 550 nm: ' + ', '.join(
                                 '%.0f: %+.3f' % z for z in h.items())))
    m = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase0_stability_pairs_windows.csv'))
    m = m[m['pair'].str.contains('recalibration') & (m['sky'] == 'all')]
    for _, r in m.iterrows():
        rows.append(dict(test='MEASURED (task 4)', case='%s, %s' % (r['pair'], r['channel']),
                         d_fwhm=r['d_fwhm'], sd_windows=np.nan, n=r['n_a'] + r['n_b'],
                         note='+- %.3f' % r['d_fwhm_err']))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description='The public HYPSTAR cal files (v2.1)')
    ap.add_argument('--fetch', action='store_true', help='download missing files')
    if ap.parse_args(argv).fetch:
        fetch()
    lab = labcal.load_wl_coefs()
    var, wav, cal, data = [], [], {}, {}
    for sn, k, p in files():
        h = sha256(p)
        print('%s  %s  %s' % (h, os.path.basename(p), 'ok' if SHA256.get(
            os.path.basename(p)) == h else 'NOT IN SHA256'))
        v, r, c, d = inspect(sn, k, p, lab)
        var += v
        wav += r
        cal[sn, k], data[sn, k] = c, d
    var, wav = pd.DataFrame(var), pd.DataFrame(wav)
    dt, jt = dates_table(cal), jump_tests(data)
    for n, t in (('_variables', var), ('', wav), ('_dates', dt), ('_jump', jt)):
        t.to_csv(os.path.join(WIGGLES_DIR, 'phase0_calfiles%s.csv' % n), index=False,
                 float_format='%.5g')
    pd.set_option('display.width', 230, 'display.max_columns', 30, 'display.max_colwidth', 90)
    print('\nvariables (same set in every file: %s)' % (
        var[~var['variable'].str.startswith('attr')].groupby('cal')['variable'].apply(
            frozenset).nunique() == 1))
    print(var[var['cal'] == name('122304', 'IRR')][['variable', 'shape', 'srf_like']].to_string(
        index=False))
    print('SRF-like, all files:')
    print(var[var['srf_like']].groupby(['variable', 'long_name']).size().to_string())
    print('\nwavelengths')
    print(wav.to_string(index=False))
    print('\ndates')
    print(dt.to_string(index=False))
    print('\nFWHM_E at recalibration')
    print(jt.to_string(index=False, float_format='%.4f'))


if __name__ == '__main__':
    main()
