"""The common window pattern on native spectra (L1A prompts task 7; `cal` half only).

In each 10 nm template window the centroid of the measured spectrum is offset from HSRS.
About a straight line (shift + stretch) those offsets share a pattern of ~0.12 nm rms on
every instrument (``wavescale_window_pattern_pre_l1a.csv``, built from L2).  Tests here, on the
native E, Ld and Lu of the ``cal`` half:

1. is it there on native E, and in every scan;
2. is it fixed in **wavelength or in pixel**: the lag of the cross-correlation between the
   residual spectra of two instruments, against the lag expected if the structure sat on
   the same pixels (their grids differ by up to ~1 nm);
3. does it follow the slant water vapour, the air mass or the sky index;
4. which change of the fit removes it (``VARIANTS``):

   - ``hsrs``      bare HSRS, linear baseline (the fit in use);
   - ``quad``      the same with a quadratic baseline (smooth curvature in a window);
   - ``h2o``       HSRS x water vapour (the slant column fitted per spectrum);
   - ``telluric``  HSRS x water vapour, O2 and O3;
   - ``kurucz``    Kurucz (2005) for HSRS;
   - ``counts``, ``counts_telluric``  the spectrum divided by its v2.1 gains, where its
     calibration date is in those files: undoes the lamp calibration.

The pattern is in -dlam (dlam = measured - reference), about an **equal-weight** straight
line over the windows, so that it carries no shift or stretch.  (The L2 one used fit-error
weights.)  The common pattern is the median over the
instruments' E and Ld, as before; Lu is kept apart, because the water's own spectrum bends
its windows.  The SRF width is held at the sequence's own Gaussian quadratic, as in the
wavelength-scale fit that uses the pattern.

**Slant water vapour** comes from the 805-845 nm band of each spectrum, with HSRS x T seen
through its SRF and a quadratic baseline.  It is a column for one homogeneous layer, so
only its relative size matters here.

Outputs: ``l1a_window_pattern{,_groups,_variants,_drivers,_lags,_shape}.csv`` here,
``hypernet/data/wavescale_window_pattern_cal.csv`` (for Part B;
``pattern`` goes with bare HSRS, ``pattern_telluric`` with the ``telluric`` reference), ``figs/l1a/
window_pattern.png``; per-sequence offsets and residual spectra under
``$OS_COLOR/hypernet/wiggles/phase0/`` (``window_pattern_fits.parquet``,
``window_pattern_resid.parquet``).  Run from the repository root::

    python -m hypernet.wiggles.l1a_window_pattern [--refit] [--workers N]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
import itertools  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import xarray as xr  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.ndimage import gaussian_filter1d  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

from hypernet import emod, labcal, srf, srfcal, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import DATA_DIR, OUT, PATTERN_L2, WIGGLES_DIR  # noqa: E402

FITS = os.path.join(OUT, 'window_pattern_fits.parquet')
RESID = os.path.join(OUT, 'window_pattern_resid.parquet')
PATTERN = os.path.join(DATA_DIR, 'wavescale_window_pattern_cal.csv')
VARIANTS = ('hsrs', 'quad', 'h2o', 'telluric', 'kurucz', 'counts', 'counts_telluric')
CHANNELS = ('E', 'Ld', 'Lu')
WINDOWS = srf.template_windows()
FINE = 0.05                             # nm, grid of the convolved reference
WATER_BAND = (805.0, 845.0)
WATER_MM = np.array([0., 2, 5, 10, 15, 20, 30, 40, 55, 75, 100, 140, 200])   # slant
STRONG = 0.01                           # 1/nm: windows whose lines fix a centroid well
NM_PX = 0.47                            # nm per pixel
HP_PX = 8.0                             # px, high-pass of the residual spectra
GROUP = ['system_id', 'cal_period', 'channel']
_S = {}


# --- the fit ----------------------------------------------------------------------------

def smooth_reference(ref, fwhm, lo, hi):
    """The reference through a Gaussian of FWHM ``fwhm(lam)``, as a spline in lam."""
    g = np.arange(lo, hi + FINE / 2, FINE)
    out = np.empty(g.size)
    for k in range(0, g.size, 100):          # width constant over 5 nm blocks
        s = float(fwhm(g[k:k + 100].mean())) / srf.FWHM_PER_SIGMA
        out[k:k + 100] = srf.convolve_gaussian(ref[0], ref[1], g[k:k + 100], s)
    return CubicSpline(g, out)


def window_shift(x, y, e, R, deg=1):
    """``(dlam, err, rms residual)`` of y = polynomial(deg) x R(x - dlam), weighted."""
    if x.size < deg + 6:
        return np.nan, np.nan, np.nan
    u = (x - x.mean()) / 5.0
    P = np.vander(u, deg + 1)

    def solve(d):
        A = P * R(x - d)[:, None] / e[:, None]
        c = np.linalg.lstsq(A, y / e, rcond=None)[0]
        return y / e - A @ c
    f = lambda d: float(np.sum(solve(d) ** 2))  # noqa: E731
    grid = np.linspace(-1.5, 1.5, 31)
    v = [f(d) for d in grid]
    k = int(np.argmin(v))
    if k in (0, grid.size - 1):
        return np.nan, np.nan, np.nan
    d = minimize_scalar(f, bounds=(grid[k - 1], grid[k + 1]), method='bounded',
                        options=dict(xatol=1e-5)).x
    h = 0.02
    c2 = (f(d + h) - 2 * f(d) + f(d - h)) / h ** 2
    chi = f(d) / max(x.size - deg - 2, 1)
    r = solve(d) * e / y
    return d, np.sqrt(2.0 / c2 * max(chi, 1.0)) if c2 > 0 else np.nan, float(np.std(r))


def detrend(lam, y, w=None):
    """``(residual, shift, stretch)`` about the (weighted) straight line."""
    x = (np.asarray(lam, float) - srfcal.LAM0) / srfcal.HALF
    y = np.asarray(y, float)
    w = np.ones(x.size) if w is None else np.asarray(w, float)
    A = np.column_stack([np.ones_like(x), x])
    c = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * y))
    return y - A @ c, c[0], c[1]


def slant_water(x, y, fwhm):
    """Slant water column (mm) from the 805-845 nm band, nan if it is not bracketed."""
    m = (x > WATER_BAND[0]) & (x < WATER_BAND[1]) & np.isfinite(y) & (y > 0)
    s = float(fwhm(825.0)) / srf.FWHM_PER_SIGMA
    if m.sum() < 30:
        return np.nan
    xx, yy = x[m], y[m]
    P = np.vander((xx - 825.0) / 20.0, 3)
    C = np.array([srf.convolve_gaussian(_S['lam_w'], f, xx, s) for f in _S['water']])
    cs = CubicSpline(WATER_MM, C, axis=0)

    def f(w):
        A = P * (cs(w) / yy)[:, None]
        r = 1.0 - A @ np.linalg.lstsq(A, np.ones(xx.size), rcond=None)[0]
        return float(np.sum(r ** 2))
    w = minimize_scalar(f, bounds=(0.0, WATER_MM[-1]), method='bounded').x
    return w if 0.05 < w < WATER_MM[-1] - 0.5 else np.nan


# --- one sequence -----------------------------------------------------------------------

def _init():
    from hypernet.wiggles.phase2_reference_check import load_kurucz
    h = whn_srf.load_reference('air')
    lam_k, f_k = load_kurucz(372.0, 905.0)
    # telluric optical depths per mm of water / per air mass, on the HSRS grid
    lam = h[0]
    m = lam >= 380.5
    lam, f = lam[m], h[1][m]
    lo, hi = 380.0, 1000.0
    lg, xw = emod.cross_section('H2O', lo - 1, hi + 1)
    _, xo = emod.cross_section('O2', lo - 1, hi + 1)
    col = emod.columns(pwv_mm=1.0)
    _S.update(hsrs=h, kurucz=(srf.vac_to_air(lam_k), f_k), lam=lam, f=f,
              tau_w=np.interp(lam, lg, xw * col['H2O']),
              tau_o2=np.interp(lam, lg, xo * col['O2']),
              t_o3=lambda am: emod.ozone_transmittance(lam, am))
    b = (lam > 795) & (lam < 855)
    _S['lam_w'] = lam[b]
    _S['water'] = [f[b] * np.exp(-w * _S['tau_w'][b]) for w in WATER_MM]
    _S['gains'] = _gains()


def _gains():
    """{(sn, 'E' or 'L'): {calibration date: gains}} of the v2.1 files."""
    from hypernet.wiggles.phase0b_calfiles import _date, files
    out = {}
    for sn, kind, p in files():
        with xr.open_dataset(p) as ds:
            out[sn, 'E' if kind == 'IRR' else 'L'] = {
                _date(d).date(): g for d, g in zip(ds['calibrationdates'].values,
                                                   ds['gains'].values.astype(float))}
    return out


def _fwhm_fn(r):
    c, a, b = [r['c0'], r['c1'], r['c2']], r['lam_ref'], r['lam_scale']
    return lambda lam: srf.fwhm_at(lam, c, a, b)


def fit_one(a):
    r, mods = a
    if not _S:
        _init()
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    am = float(emod.kasten_young_airmass(r['sza_l1a']))
    rows, res = [], []
    for ch, (w, sc) in whn_srf.channel_spectra(irr, rad).items():
        fw = _fwhm_fn(mods[ch])
        y, e, _ = srf.scan_errors(sc, flatten_px=whn_srf.FLATTEN_PX)
        water = slant_water(w, y, fw)
        wat = water if np.isfinite(water) else 20.0
        t_w = np.exp(-wat * _S['tau_w'])
        m_gas = am if ch == 'E' else emod.DIFFUSE_AIRMASS
        refs = {'hsrs': _S['hsrs'], 'kurucz': _S['kurucz'], 'h2o': (_S['lam'], _S['f'] * t_w),
                'telluric': (_S['lam'], _S['f'] * t_w * np.exp(-m_gas * _S['tau_o2']) *
                             _S['t_o3'](m_gas))}
        sn, c = r['system_id'][-6:], 'E' if ch == 'E' else 'L'
        day = pd.Timestamp(r['cal_period'].split('/')[1 if ch == 'E' else 0]).date()
        gain = _S['gains'][sn, c].get(day)
        R = {k: smooth_reference(v, fw, 384.0, 890.0) for k, v in refs.items()}
        use = {'hsrs': (y, 'hsrs', 1), 'quad': (y, 'hsrs', 2), 'h2o': (y, 'h2o', 1),
               'telluric': (y, 'telluric', 1), 'kurucz': (y, 'kurucz', 1)}
        if gain is not None and gain.size == w.size:
            use['counts'] = (y / gain, 'hsrs', 1)
            use['counts_telluric'] = (y / gain, 'telluric', 1)
        keys = {k: r[k] for k in ('row', 'site_code', 'sequence_time', 'system_id', 'cal_period',
                                  'in_table', 'sky', 'ld_ed_750', 'sza_l1a')}
        keys.update(channel=ch, airmass=am, water_mm=water)
        lines = {}
        for v, (yy, ref, deg) in use.items():
            ee = e * yy / y
            t = []
            for lo, hi in WINDOWS:
                m = (w >= lo) & (w <= hi) & np.isfinite(yy) & np.isfinite(ee) & (ee > 0)
                d, de, s = window_shift(w[m], yy[m], ee[m], R[ref], deg)
                t.append(dict(lam_center=0.5 * (lo + hi), off=-d, off_err=de, rms=s))
            t = pd.DataFrame(t)
            ok = np.isfinite(t['off']) & np.isfinite(t['off_err'])
            t['resid'] = np.nan
            if ok.sum() >= 8:
                t.loc[ok, 'resid'], sh, st = detrend(t['lam_center'][ok], t['off'][ok])
                lines[v] = (sh, st)
                t['shift'], t['stretch'] = sh, st
            rows.append(t.assign(variant=v, **keys))
        # residual spectra with the windows' mean shift + stretch only
        px = np.arange(w.size) + _first_px(sn, c, w)
        inside = np.zeros(w.size, bool)
        for lo, hi in WINDOWS:
            inside |= (w >= lo) & (w <= hi)
        for v in ('hsrs', 'telluric', 'counts_telluric'):
            if v not in lines:
                continue
            yy, ref, _ = use[v]
            sh, st = lines[v]
            true = w + sh + st * (w - srfcal.LAM0) / srfcal.HALF
            m = inside & np.isfinite(yy)
            q = np.where(m, yy / np.where(m, R[ref](np.clip(true, 384, 890)), 1.0), 0.0)
            s = gaussian_filter1d(q, HP_PX) / np.maximum(gaussian_filter1d(m * 1.0, HP_PX), 1e-9)
            rr = np.where(m, q / np.where(m, s, 1.0) - 1.0, np.nan)
            res.append(pd.DataFrame(dict(px=px[m], lam=w[m], true=true[m], r=rr[m]))
                       .assign(variant=v, **{k: keys[k] for k in (
                           'system_id', 'cal_period', 'channel', 'sequence_time', 'in_table')}))
    return pd.concat(rows), pd.concat(res)


def _first_px(sn, c, w):
    g, px = labcal.grid_for(sn, c, return_px=True)
    if g.size != w.size or np.abs(g - w).max() > 0.02:
        raise ValueError('grid of %s %s does not match the lab grid' % (sn, c))
    return int(px[0])


def refit(workers):
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    s = pd.read_parquet(os.path.join(OUT, 'srf_models.parquet'))
    s = s[(s['method'] == 'template') & (s['split'] == 'cal')] if 'split' in s else s
    seqs = s.drop_duplicates(['row', 'sequence_time'])[['row', 'sequence_time', 'split',
                                                        'in_table']]
    seqs = seqs.merge(idx.drop(columns=[c for c in ('split', 'in_table') if c in idx]),
                      on=['row', 'sequence_time'])
    assert (seqs['split'] == 'cal').all()
    jobs = []
    for r in seqs.to_dict('records'):
        g = s[(s['row'] == r['row']) & (s['sequence_time'] == r['sequence_time'])]
        jobs.append((r, {c: g[g['channel'] == c].iloc[0].to_dict() for c in CHANNELS}))
    with get_context('spawn').Pool(workers, _init) as pool:
        out = pool.map(fit_one, jobs, chunksize=1)
    f, r = (pd.concat([o[k] for o in out], ignore_index=True) for k in (0, 1))
    f.to_parquet(FITS)
    r.to_parquet(RESID)
    print('%d cal sequences fitted' % len(jobs))
    return f, r


# --- analysis ---------------------------------------------------------------------------

def rms(v):
    v = np.asarray(v, float)
    return float(np.sqrt(np.nanmean(v ** 2)))


def group_patterns(f, variant='hsrs'):
    """windows x (instrument, period, channel): medians over the clear sequences."""
    g = f[(f['variant'] == variant) & f['in_table'].astype(bool)]
    return g.pivot_table(index='lam_center', columns=GROUP, values='resid', aggfunc='median')


def common(p):
    """Median over the instruments (periods averaged first), about its straight line."""
    q = p.T.groupby(level=['system_id', 'channel']).mean().T
    m = q.median(axis=1)
    return pd.Series(detrend(m.index, m.values)[0], m.index)


def mean_corr(p):
    c = p.corr().values
    return float(np.median(c[np.triu_indices_from(c, 1)])) if c.shape[0] > 1 else np.nan


def variants_table(f, old):
    rows = []
    for v in VARIANTS:
        for ch in CHANNELS:
            p = group_patterns(f[f['channel'] == ch], v)
            if p.empty:
                continue
            b = group_patterns(f[f['channel'] == ch], 'hsrs')[p.columns]   # same groups
            c, cb = common(p), common(b)
            rows.append(dict(variant=v, channel=ch, n_groups=p.shape[1],
                             rms_group=np.median([rms(p[k]) for k in p]),
                             rms_group_hsrs=np.median([rms(b[k]) for k in b]),
                             rms_common=rms(c), rms_common_hsrs=rms(cb),
                             var_removed=1 - rms(c) ** 2 / rms(cb) ** 2,
                             left=left_after(f, v, ch, c), corr_groups=mean_corr(p), corr_old=float(c.corr(old)),
                             rms_within=1e2 * f[(f['variant'] == v) & (f['channel'] == ch) &
                                                f['in_table'].astype(bool)]['rms'].median()))
    return pd.DataFrame(rows)


def left_after(f, v, ch, c):
    """Median over the clear sequences of the rms left once the common pattern is removed."""
    g = f[(f['variant'] == v) & (f['channel'] == ch) & f['in_table'].astype(bool)]
    w = g.pivot_table(index=['system_id', 'sequence_time'], columns='lam_center', values='resid')
    return float(((w - c) ** 2).mean(axis=1).pow(.5).median())


def line_strength(fwhm=2.5):
    """Per window, rms of d ln R / d lam (1/nm) beyond a straight line: how well the solar
    lines fix a centroid.  A residual structure of rms s moves it by about s / strength."""
    R = smooth_reference(whn_srf.load_reference('air'), lambda lam: fwhm, 384.0, 890.0)
    out = {}
    for lo, hi in WINDOWS:
        x = np.arange(lo, hi, 0.1)
        y = R(x, 1) / R(x)
        out[0.5 * (lo + hi)] = float(np.std(y - np.polyval(np.polyfit(x, y, 1), x)))
    return pd.Series(out)


def common_residual(r, variant, channel, step=0.5):
    """``(lam, residual)`` common to the groups, inside the windows."""
    S = stack(r, variant, channel)
    g = np.arange(392, 868, step)
    g = g[[any(lo + 1 < z < hi - 1 for lo, hi in WINDOWS) for z in g]]
    return g, np.median([np.interp(g, t['lam'], t['r']) for t in S.values()], axis=0)


def shape_test(r, variant='telluric', channel='E', fwhm=2.5):
    """How much of the common residual an SRF error can make: regression on the first to
    fourth derivatives of R (shift, width, asymmetry, kurtosis) and on an additive veil,
    each with a coefficient linear in wavelength.  ``r2_cv``: fitted on every other window
    and tested on the rest."""
    g, y = common_residual(r, variant, channel)
    f = np.arange(384.0, 890.0, FINE)
    R = smooth_reference(whn_srf.load_reference('air'), lambda lam: fwhm, 384.0, 890.0)
    hp = HP_PX * NM_PX / FINE
    d = [R(f)]
    for _ in range(4):
        d.append(np.gradient(d[-1], FINE))
    base = {n: d[i] / d[0] for i, n in enumerate(('shift', 'width', 'asymmetry', 'kurtosis'), 1)}
    base['veil'] = gaussian_filter1d(d[0], hp) / d[0]
    cols = {k: np.interp(g, f, v - gaussian_filter1d(v, hp)) for k, v in base.items()}
    x = (g - srfcal.LAM0) / srfcal.HALF
    even = (np.floor(g / 10).astype(int) % 2) == 0

    def r2(names):
        X = np.column_stack([cols[k] * z for k in names for z in (np.ones_like(x), x)])
        b = np.linalg.lstsq(X, y, rcond=None)[0]
        pred = np.empty_like(y)
        for tr in (even, ~even):
            pred[~tr] = X[~tr] @ np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]
        s = np.sum(y ** 2)
        return 1 - np.sum((y - X @ b) ** 2) / s, 1 - np.sum((y - pred) ** 2) / s
    rows = []
    for k, names in [(k, [k]) for k in cols] + [('all', list(cols))]:
        a, b = r2(names)
        rows.append(dict(channel=channel, variant=variant, terms=k, r2=a, r2_cv=b))
    return pd.DataFrame(rows)


def reference_test(r):
    """The common residual against the HSRS's own uncertainty and against Kurucz / HSRS."""
    from hypernet import refspec
    from hypernet.wiggles.phase2_reference_check import load_kurucz
    with xr.open_dataset(refspec.hsrs_path()) as ds:
        w = ds['Vacuum Wavelength'].values
        for v in [v for v in ds.variables if 'unc' in v.lower()]:
            print('HSRS %s (%s; %s)' % (v, ds[v].attrs.get('units'), ds[v].attrs.get('long_name')))
            for lo, hi in ((390, 460), (460, 690), (850, 870)):
                m = (w > lo) & (w < hi)
                u = np.asarray(ds[v].values[m], float)
                print('  %d-%d nm: median %.3g; over SSI %.3g' % (
                    lo, hi, np.nanmedian(u), np.nanmedian(u / ds['SSI'].values[m])))
    f = np.arange(384.0, 890.0, FINE)
    lam_k, f_k = load_kurucz(372.0, 905.0)
    q = smooth_reference((srf.vac_to_air(lam_k), f_k), lambda z: 2.5, 384, 890)(f) / \
        smooth_reference(whn_srf.load_reference('air'), lambda z: 2.5, 384, 890)(f)
    q = q / gaussian_filter1d(q, HP_PX * NM_PX / FINE) - 1.0
    for ch in ('E', 'Ld'):
        g, y = common_residual(r, 'telluric', ch)
        k = np.interp(g, f, q)
        for lo, hi in ((390, 460), (460, 600), (600, 690), (850, 870)):
            m = (g > lo) & (g < hi)
            print('  %s %d-%d nm: common residual rms %.2f %%, Kurucz/HSRS %.2f %%, correlation '
                  '%.2f' % (ch, lo, hi, 100 * rms(y[m]), 100 * rms(k[m]),
                            np.corrcoef(y[m], k[m])[0, 1]))
    a, b = (common_residual(r, 'telluric', ch)[1] for ch in ('E', 'Ld'))
    print('  common residual, E against Ld: correlation %.2f' % np.corrcoef(a, b)[0, 1])


def offset_with_sky(f, new):
    """Slope of the L - E offsets with ``ld_ed_750``, group means removed; nm per 0.1 of the
    index.  Three averages over the windows: the median; the mean weighted by the fit errors
    of task 3 (what ``SRFModel.offset``, used in task 4, does); and that weighted mean after
    the common pattern ``new`` is removed.  If only the second drifts, the drift is the
    weights moving along the pattern."""
    s = pd.read_parquet(os.path.join(OUT, 'scale_windows.parquet'))
    s = s[(s['split'] == 'cal') & s['ok'].astype(bool)].assign(variant='hsrs')
    s = s.assign(off=-s['dlam'], off_err=s['dlam_err'])
    ix = ['system_id', 'cal_period', 'sequence_time', 'ld_ed_750']
    rows = []
    for v, g in (('hsrs', s), ('telluric', f[f['variant'] == 'telluric'])):
        w, e = (g.pivot_table(index=ix, columns=['channel', 'lam_center'], values=c)
                for c in ('off', 'off_err'))

        def wmean(ch, pat):
            q = e[ch] ** -2.0
            return ((w[ch] - pat) * q).sum(axis=1) / q.sum(axis=1)
        for ch in ('Ld', 'Lu'):
            stats = {'median': (w[ch] - w['E']).median(axis=1)}
            if v == 'hsrs':
                stats['weighted'] = wmean(ch, 0.0) - wmean('E', 0.0)
                stats['weighted, pattern removed'] = wmean(ch, new) - wmean('E', new)
            for nm, d in stats.items():
                d = d.rename('d').reset_index().dropna()
                k = [d['system_id'], d['cal_period']]
                x, y = (d[c] - d.groupby(k)[c].transform('mean') for c in ('ld_ed_750', 'd'))
                b = (x @ y) / (x @ x)
                se = np.sqrt(np.sum((y - b * x) ** 2) / (len(d) - 10) / (x @ x))
                rows.append(dict(variant=v, offset=ch + ' - E', average=nm, slope=b / 10,
                                 err=se / 10, n=len(d)))
    return pd.DataFrame(rows)


def scan_test(f, strong):
    """Pattern of each scan (Gaussian width free: ``scan_template``) over the windows
    ``strong``, against the common pattern of its channel."""
    t = pd.read_parquet(os.path.join(OUT, 'scan_template.parquet'))
    t = t[(t['split'] == 'cal') & t['in_table'].astype(bool) & t['ok']]
    rows = []
    for k, g in t.groupby(GROUP + ['sequence_time', 'scan']):
        if len(g) >= 20:
            rows.append(pd.DataFrame(dict(lam_center=g['lam_center'].values, resid=detrend(
                g['lam_center'], -g['dlam'])[0])).assign(**dict(zip(
                    GROUP + ['sequence_time', 'scan'], k))))
    s = pd.concat(rows)
    out = []
    for ch, g in s.groupby('channel'):
        com = common(g.pivot_table(index='lam_center', columns=GROUP, values='resid',
                                   aggfunc='median'))
        w = g.pivot_table(index=GROUP + ['sequence_time', 'scan'], columns='lam_center',
                          values='resid')
        cc = w[strong].T.corrwith(com[strong])
        mean = w.groupby(level=GROUP + ['sequence_time']).transform('mean')
        out.append(dict(channel=ch, n_scans=len(w), rms_common=rms(com),
                        corr_median=cc.median(), corr_p05=cc.quantile(.05),
                        scan_sd=float(np.sqrt(np.nanmedian(((w - mean)[strong] ** 2).mean(axis=0) * 6 / 5)))
                        ))
    return pd.DataFrame(out)


def drivers(f, variant='hsrs'):
    """Per window and channel: resid = group mean + a water + b air mass + c sky index,
    over all the cal sequences; ``zero`` = the common pattern extrapolated to no water."""
    rows = []
    for ch in CHANNELS:
        g = f[(f['variant'] == variant) & (f['channel'] == ch) & np.isfinite(f['water_mm'])]
        for lam, t in g.groupby('lam_center'):
            t = t[np.isfinite(t['resid'])].copy()
            for which, cols in (('water', ['water_mm']), ('airmass', ['airmass']),
                                ('sky', ['ld_ed_750']),
                                ('joint', ['water_mm', 'airmass', 'ld_ed_750'])):
                k = [t['system_id'], t['cal_period']]
                X = np.column_stack([t[c] - t.groupby(k)[c].transform('mean') for c in cols])
                y = (t['resid'] - t.groupby(k)['resid'].transform('mean')).values
                # robust: clip at 4 MAD once
                for _ in range(2):
                    b = np.linalg.lstsq(X, y, rcond=None)[0]
                    r = y - X @ b
                    s = 1.4826 * np.median(np.abs(r - np.median(r)))
                    keep = np.abs(r) < 4 * s
                    if keep.all():
                        break
                    X, y = X[keep], y[keep]
                cov = np.linalg.inv(X.T @ X) * np.sum((y - X @ b) ** 2) / (
                    len(y) - X.shape[1] - t.groupby(k).ngroups)
                for c, bb, se in zip(cols, b, np.sqrt(np.diag(cov))):
                    rows.append(dict(variant=variant, channel=ch, lam_center=lam, fit=which,
                                     driver=c, slope=bb, slope_err=se, n=len(y),
                                     sd_driver=float(t[c].std()), mean_driver=t[c].mean()))
    return pd.DataFrame(rows)


def stack(r, variant, channel):
    """Mean residual spectrum per group on its own pixels (clear sequences)."""
    g = r[(r['variant'] == variant) & (r['channel'] == channel) & r['in_table'].astype(bool)]
    out = {}
    for k, t in g.groupby(GROUP):
        a = t.groupby('px').agg(lam=('true', 'median'), r=('r', 'median'))
        out[k] = a
    return out


def lag_of(a, b, lo, hi, maxlag=3.0):
    """Lag (nm) that best aligns b with a (b's features sit at +lag), and the correlation
    there and at zero lag."""
    x = np.arange(lo, hi, FINE)

    def on(t, d=0.0):
        v = np.interp(x + d, t['lam'].values, t['r'].values)
        gap = np.abs(t['lam'].values[np.clip(np.searchsorted(t['lam'].values, x + d), 0,
                                             len(t) - 1)] - x - d) > 1.0
        return np.where(gap, np.nan, v)
    ya = on(a)
    lags = np.arange(-maxlag, maxlag + 1e-9, FINE)
    cc = []
    for d in lags:
        yb = on(b, d)
        m = np.isfinite(ya) & np.isfinite(yb)
        cc.append(np.corrcoef(ya[m], yb[m])[0, 1])
    cc = np.array(cc)
    k = int(np.argmax(cc))
    return lags[k], cc[k], cc[np.argmin(np.abs(lags))]


def lag_test(r, variant='telluric', bands=((390, 570), (580, 690))):
    S = {}
    for ch in ('E', 'Ld'):
        for k, v in stack(r, variant, ch).items():
            S[k] = v
    rows = []
    for a, b in itertools.combinations(S, 2):
        if a[0] == b[0] and a[2] == b[2]:
            continue
        for lo, hi in bands:
            j = S[a].join(S[b], lsuffix='_a', rsuffix='_b', how='inner')
            m = (j['lam_a'] > lo) & (j['lam_a'] < hi)
            lag, c, c0 = lag_of(S[a], S[b], lo, hi)
            rows.append(dict(variant=variant, a='%s %s %s' % a, b='%s %s %s' % b, lo=lo, hi=hi,
                             same_instrument=a[0] == b[0], channels=a[2] + b[2],
                             lag=lag, corr=c, corr0=c0,
                             lag_if_pixel=float((j['lam_b'] - j['lam_a'])[m].median())))
    return pd.DataFrame(rows)


def lag_summary(t, cmin=0.5):
    rows = []
    for (v, lo, hi), g in t.groupby(['variant', 'lo', 'hi']):
        u = g[(g['corr'] > cmin)]
        if len(u) > 5:
            x, y = u['lag_if_pixel'].values, u['lag'].values
            A = np.column_stack([x, np.ones_like(x)])
            b = np.linalg.lstsq(A, y, rcond=None)[0]
            rows.append(dict(variant=v, lo=lo, hi=hi, n_pairs=len(g), n_used=len(u),
                             corr0=g['corr0'].median(), corr=g['corr'].median(), slope=b[0],
                             offset_range=np.ptp(x), rms_lag=rms(y), rms_lag_minus_px=rms(y - x)))
    return pd.DataFrame(rows)


def figure(new, old, f, tab):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    blue, orange, green, grey = '#2a78d6', '#eb6834', '#1baf7a', '#8a8a86'
    fig, ax = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True, layout='constrained')
    p = group_patterns(f[f['channel'] != 'Lu'])
    for a in ax:
        a.axhline(0, color='#c9c8c2', lw=0.8, zorder=0)
        a.grid(axis='y', color='#eceae4', lw=0.6)
        a.set_ylabel('offset about the line (nm)')
        for s in ('top', 'right'):
            a.spines[s].set_visible(False)
    for i, k in enumerate(p):
        ax[0].plot(p.index, p[k], '.', ms=4, color=grey, alpha=.6,
                   label='one instrument, period and channel' if i == 0 else None)
    ax[0].plot(old.index, old.values, 's', mfc='none', ms=7, color=orange, label='from L2 (in use)')
    ax[0].plot(new.index, new.values, 'o', ms=6, color=blue, label='native, calibration half')
    ax[0].set_title('a. The pattern on native spectra', loc='left', fontsize=10)
    e = {v: common(group_patterns(f[f['channel'] == 'E'], v)) for v in ('hsrs', 'telluric')}
    ax[1].plot(e['hsrs'].index, e['hsrs'].values, 'o', ms=6, color=blue, label='E against HSRS')
    ax[1].plot(e['telluric'].index, e['telluric'].values, 'D', ms=5, color=green,
               label='E against HSRS with water vapour, O₂ and O₃')
    ax[1].set_title('b. Effect of the absorption lines', loc='left', fontsize=10)
    ax[1].set_xlabel('window centre (nm)')
    for a in ax:
        a.legend(frameon=False, fontsize=8.5, ncols=3, loc='upper right')
        a.set_ylim(-0.5, 0.6)
    fig.savefig(os.path.join(WIGGLES_DIR, 'figs', 'l1a', 'window_pattern.png'), dpi=150)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--refit', action='store_true')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    if a.refit or not os.path.exists(FITS):
        f, r = refit(a.workers)
    else:
        f, r = pd.read_parquet(FITS), pd.read_parquet(RESID)
    pd.set_option('display.width', 220)
    old = pd.Series(srfcal.load_window_pattern(PATTERN_L2))
    old.index.name = 'lam_center'
    old0 = pd.Series(detrend(old.index, old.values)[0], old.index)

    # check against the task 3 fits (same model, other code)
    s = pd.read_parquet(os.path.join(OUT, 'scale_windows.parquet'))
    j = f[f['variant'] == 'hsrs'].merge(s[['row', 'sequence_time', 'channel', 'lam_center',
                                           'dlam', 'ok']],
                                        on=['row', 'sequence_time', 'channel', 'lam_center'])
    d = (j['off'] + j['dlam'])[j['ok'].astype(bool)].abs()
    print('against task 3 offsets: median |diff| %.4f, 99 %% %.4f nm (%d windows)'
          % (d.median(), d.quantile(.99), len(d)))

    P = group_patterns(f[f['channel'] != 'Lu'])
    new = common(P)
    per = pd.DataFrame({ch: common(group_patterns(f[f['channel'] == ch])) for ch in CHANNELS})
    q = P.T.groupby(level=['system_id', 'channel']).mean().T
    tab = pd.DataFrame(dict(pattern=new, scatter=q.std(axis=1), n_groups=q.notna().sum(axis=1),
                            old=old, old_line=old0, diff=new - old0))
    tab = tab.join(per.add_prefix('common_'))
    for v in ('telluric', 'h2o', 'kurucz', 'quad'):
        tab['E_' + v] = common(group_patterns(f[f['channel'] == 'E'], v))
    tab.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern.csv'), float_format='%.4f')
    tel = group_patterns(f[f['channel'] != 'Lu'], 'telluric')
    tab['pattern_telluric'] = common(tel)
    tab[['pattern', 'scatter', 'n_groups', 'pattern_telluric']].to_csv(PATTERN, float_format='%.4f')
    P.columns = ['%s %s %s' % c for c in P.columns]
    P.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern_groups.csv'), float_format='%.4f')
    print('\nnew pattern: rms %.3f nm (L2: %.3f), correlation %.3f, rms difference %.3f, max %.3f'
          % (rms(new), rms(old0), new.corr(old0), rms(new - old0), (new - old0).abs().max()))
    print(tab.round(3).to_string())
    print('\ncorrelations between groups: all %.2f; E %.2f; Ld %.2f; Lu %.2f; common E-Ld %.2f, '
          'Ld-Lu %.2f' % (mean_corr(P), *[mean_corr(group_patterns(f[f['channel'] == c]))
                                         for c in CHANNELS],
                          per['E'].corr(per['Ld']), per['Ld'].corr(per['Lu'])))
    ls = line_strength()
    strong, weak = list(ls.index[ls > STRONG]), list(ls.index[ls <= STRONG])
    print('\nline strength (1/nm):', ', '.join('%d: %.3f' % z for z in ls.items()))
    print('strong windows: %d; weak: %s.  Pattern rms strong %.3f, weak %.3f; |pattern| against '
          '1/strength: Spearman %.2f' % (len(strong), ['%d' % z for z in weak], rms(new[strong]),
                                         rms(new[weak]), new.abs().corr(1 / ls, method='spearman')))
    print('rms difference from the L2 pattern, strong %.3f, weak %.3f; group correlation, strong '
          '%.2f' % (rms((new - old0)[strong]), rms((new - old0)[weak]),
                    mean_corr(group_patterns(f[f['channel'] != 'Lu']).loc[strong])))
    for v in ('telluric', 'kurucz', 'quad'):
        for ch in ('E', 'Ld'):
            c, b = (common(group_patterns(f[f['channel'] == ch], z)) for z in (v, 'hsrs'))
            print('  %s %s: rms strong %.3f (hsrs %.3f), weak %.3f (%.3f)' % (
                v, ch, rms(c[strong]), rms(b[strong]), rms(c[weak]), rms(b[weak])))
    sc = scan_test(f, strong)
    print('\nscans\n' + sc.round(3).to_string(index=False))
    v = variants_table(f, old0)
    v.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern_variants.csv'), index=False,
             float_format='%.4f')
    print('\nvariants (rms nm; rms_within %)\n' + v.round(3).to_string(index=False))

    dr = pd.concat([drivers(f, x) for x in ('hsrs', 'telluric')])
    dr.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern_drivers.csv'), index=False,
              float_format='%.5g')
    w = f[(f['variant'] == 'hsrs')].drop_duplicates(['row', 'sequence_time', 'channel'])
    print('\nslant water (mm) by channel\n', w.groupby('channel')['water_mm'].describe().round(1))
    for var in ('hsrs', 'telluric'):
        u = dr[dr['variant'] == var].copy()
        u['t'] = u['slope'] / u['slope_err']
        print('\n%s: |t| > 4 windows per driver (single fits; joint fit)' % var)
        print(u.assign(sig=u['t'].abs() > 4).pivot_table(
            index=['fit', 'driver'], columns='channel', values='sig', aggfunc='sum').to_string())
        x = u[(u['channel'] == 'E') & (u['fit'] == 'water')].set_index('lam_center')
        eff = x['slope'] * x['mean_driver']
        com = common(group_patterns(f[f['channel'] == 'E'], var))
        zero = pd.Series(detrend(com.index, (com - eff).values)[0], com.index)
        print('  E pattern rms %.3f; extrapolated to no water %.3f; part linear in water %.3f nm, '
              'corr(part, pattern) %.2f' % (rms(com), rms(zero), rms(eff), eff.corr(com)))
        big = x[x['t'].abs() > 4]
        print('  E, change per 10 mm:', ', '.join('%d: %+.3f+-%.3f' % (
            k, 10 * z['slope'], 10 * z['slope_err']) for k, z in big.iterrows()))
    L = pd.concat([lag_test(r, x) for x in ('hsrs', 'telluric', 'counts_telluric')])
    L.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern_lags.csv'), index=False,
             float_format='%.4f')
    print('\nlag against the lag of fixed pixels (slope 0: wavelength, 1: pixel)\n' +
          lag_summary(L).round(3).to_string(index=False))
    for x in ('hsrs', 'telluric', 'counts_telluric'):
        for ch in ('E', 'Ld'):
            g, c = common_residual(r, x, ch)
            one = [rms(np.interp(g, t['lam'], t['r'])) for t in stack(r, x, ch).values()]
            print('%s %s: residual rms, one group %.2f %%, common %.2f %%' % (
                x, ch, 100 * np.median(one), 100 * rms(c)))
    st = pd.concat([shape_test(r, 'telluric', ch) for ch in ('E', 'Ld')])
    st.to_csv(os.path.join(WIGGLES_DIR, 'l1a_window_pattern_shape.csv'), index=False,
              float_format='%.4f')
    print('\ncommon residual (telluric) explained by an SRF error\n' +
          st.round(3).to_string(index=False))
    reference_test(r)
    print('\nL - E offset against the sky index, nm per 0.1 (cal half)\n' +
          offset_with_sky(f, new).round(4).to_string(index=False))

    # effect on the fitted scale
    rows = []
    u = f[(f['variant'] == 'hsrs') & f['in_table'].astype(bool)].dropna(subset=['off', 'off_err'])
    for k, g in u.groupby(GROUP + ['sequence_time']):
        o = {}
        for nm, pt in (('old', old), ('new', new)):
            _, o['sh_' + nm], o['st_' + nm] = detrend(
                g['lam_center'], g['off'] - pt.reindex(g['lam_center']).values,
                1 / g['off_err'] ** 2)
        rows.append(dict(zip(GROUP, k), **o))
    z = pd.DataFrame(rows)
    print('\nchange of the fitted scale, new - old pattern (weighted fit, clear cal): shift '
          '%+.3f, stretch %+.3f nm (medians)' % ((z.sh_new - z.sh_old).median(),
                                                 (z.st_new - z.st_old).median()))
    print(z.groupby(GROUP)[['sh_old', 'sh_new', 'st_old', 'st_new']].median().round(3).to_string())
    figure(new, old0, f, tab)


if __name__ == '__main__':
    main()
