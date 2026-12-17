"""Uncertainty of the corrected Ed, for the technical note (L1A prompts, task 20b).

For each clear sequence of the three narrow-E instruments, the default correction
(``InterpolationWavSRF`` with the final table, period scales, linear water and O2 bands) is run
once as it is and once per input moved by its own 1-sigma error.  The change of Ed is that
input's term; the terms are added in quadrature.

Terms, % of Ed:

- ``random``: scatter of the E scans (error of the mean, broadband changes removed), carried
  through the interpolation weights;
- ``srf_E``, ``srf_L``: the three FWHM coefficients, along the axes of their covariance;
- ``scale``: shift and stretch of E and L, each moved by the spread between sequences (1.4826
  MAD).  The spread, not the error of the median: one median serves a whole calibration period;
- ``emod``: SZA bin, water vapour (50 %), ozone (10 %): ``emod.emod_perturbations``;
- ``weights``: the widths refitted with each window weighted by its scatter, against the equal
  weights of the table (the full difference, for E and L together);
- ``shape_p``: the E exponent moved by half of its 95 % interval over 1.96, widths refitted;
- ``fine``: solar fine structure the model does not have.  E / model is not smooth; going from
  the E width to the L width would smooth it, and the correction does not.  The term is the
  median over the sequences of (smoothed - not smoothed), so noise averages out.
  Zero where the interpolation is linear.

Not a 1-sigma error but given beside them: ``correction``, what the method changes
(corrected / linear - 1), and ``not_applied``, what it would change in the bands that stay
linear.  A common scale of the solar model cancels and has no term.  The absolute calibration
of the instrument is not here either: the files do not give it.

The finite differences are checked against 300 Monte Carlo draws for one sequence per
calibration period (``mc_ratio``).  Reads L1A irradiance only; prints summaries only.

Writes ``note_uncertainty.csv`` (bands x terms), ``note_uncertainty_spectrum.csv`` (medians over
sequences in 5 nm bins; relative uncertainties, no measured spectrum).
Run from the repository root: ``python -m hypernet.wiggles.note_uncertainty [--workers 12]``.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.ndimage import gaussian_filter1d, median_filter  # noqa: E402

from hypernet import edinterp, emod, srf, srfcal, srftable, whn_l1a, whn_srf  # noqa: E402
from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF  # noqa: E402
from hypernet.wiggles import OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import final_table as ft  # noqa: E402
from hypernet.wiggles import l1a_shape as ls  # noqa: E402
from hypernet.wiggles.phase1_instrument import _aggregate  # noqa: E402

GRID = np.arange(392.0, 900.5, 0.5)
ONE_SIGMA = ('random', 'srf_E', 'srf_L', 'scale', 'emod', 'weights', 'shape_p', 'fine')
CSV = os.path.join(WIGGLES_DIR, 'note_uncertainty.csv')
SPECTRUM = os.path.join(WIGGLES_DIR, 'note_uncertainty_spectrum.csv')
MC = 300


def bands(w):
    """{name: mask} of the rows of the table."""
    near = {n: np.abs(w - x) <= 5 for n, x in wm.LINES10.items()}
    solar = np.any([near[n] for n in wm.SOLAR5], axis=0)
    line = np.any(list(near.values()), axis=0)
    lin = edinterp.linear_share(w, edinterp.LINEAR_WATER + edinterp.LINEAR_O2) > 0
    cahk = (w >= 392) & (w <= 402)
    return {'five solar lines': solar & ~lin, 'Ca H/K': cahk,
            'away from lines, 400-680 nm': (w >= 402) & (w <= 680) & ~line & ~lin,
            'O2 bands (linear)': ((w >= 681) & (w <= 700)) | ((w >= 755) & (w <= 775)),
            'water bands (linear)': ((w >= 700) & (w <= 745)) | ((w >= 785) & (w <= 845)) |
                                    ((w >= 888) & (w <= 900))}


def alternatives(q):
    """Per calibration period: the models with scatter-weighted windows, the E model with p
    moved, and the spread of the scales between sequences."""
    keys = pd.MultiIndex.from_frame(q[['row', 'sequence_time']])
    f = ft._pick(pd.read_parquet(os.path.join(OUT, 'template_fits.parquet')), keys)
    f = f[f['ok'].astype(bool) & (f['fit'] == 'gauss')]
    prof = ft._pick(pd.concat([pd.read_parquet(ls.PROFILES), pd.read_parquet(ft.PROFILES_TEST)],
                              ignore_index=True), keys)
    win = ft._pick(pd.read_parquet(os.path.join(OUT, 'scale_windows.parquet')), keys)
    sc = ft.scales(win, srfcal.load_window_pattern(ft.PATTERN))
    sh = pd.read_csv(os.path.join(WIGGLES_DIR, 'l1a_shape.csv'))
    sh = sh[(sh['test'] == 'rule') & (sh['channel'] == 'E')].set_index(['system_id', 'cal_period'])
    out = {}
    for (inst, cal), g in q.groupby(['system_id', 'cal_period']):
        t = srftable.load_srf_table(ft.TABLE)
        row = t[(t['instrument'] == inst) & (t['cal_period'] == cal) & (t['channel'] == 'E')].iloc[0]
        x = f[(f['system_id'] == inst) & (f['cal_period'] == cal)]
        d = {}
        for c in ('E', 'Ld'):
            a = _aggregate(x[x['channel'] == c])
            kw = dict(scale_cov=True, instrument=inst)
            mad = srf.SRFModel.from_lines(c, a, **kw)
            eq = srf.SRFModel.from_lines(c, a.assign(fwhm_err=0.05, mu_err=0.05), **kw)
            d['dw_' + c] = np.asarray(mad.coeffs) - np.asarray(eq.coeffs)
        r = sh.loc[(inst, cal)]
        sp = (r['p_hi'] - r['p_lo']) / 2 / 1.96
        p0 = float(row['shape_p'])
        d['p'] = (p0, sp)
        d['dp'] = np.asarray(ls.width_model(prof, inst, cal, 'E', p0 + sp).coeffs) - np.asarray(
            ls.width_model(prof, inst, cal, 'E', p0).coeffs)
        for c in ('E', 'Ld'):
            s = sc[(sc['instrument'] == inst) & (sc['cal_period'] == cal) & (sc['channel'] == c)]
            d['sd_' + c] = [float(1.4826 * np.median(np.abs(s[k] - s[k].median())))
                            for k in ('shift', 'stretch')]
        out[(inst, cal)] = d
    return out


def axes(cov):
    v, u = np.linalg.eigh(np.asarray(cov, float))
    return (u * np.sqrt(np.clip(v, 0, None))).T


def one(a):
    r, alt, mc = a
    irr = whn_l1a.load_l1a_irr(r['L1A_IRR'])
    wL = whn_l1a.load_l1c(r['L1C_ALL'])['wave']
    wE = irr['wave']
    mean, err, _ = srf.scan_errors(irr['scans'], flatten_px=whn_srf.FLATTEN_PX)
    sza = float(np.nanmean(irr['sza']))

    def build(**kw):
        mf = InterpolationWavSRF()
        mf.setup(sza, 'w', wE, r['system_id'], r['sequence_time'], **kw)
        return mf
    mf = build()
    cE, cL, sE, sL = mf.nominal_inputs()
    f = lambda ce=cE, cl=cL, se=sE, sl=sL, y=mean: mf.meas_function(wL, wE, y, ce, cl, se, sl)
    base = f()
    rel = lambda x: x / base - 1.0
    out = {}
    i, w = edinterp.linear_weights(wE, wL)
    out['random'] = np.hypot((1 - w) * err[i], w * err[i + 1]) / np.abs(base)
    quad = lambda xs: np.sqrt(np.sum(np.square(xs), axis=0))
    out['srf_E'] = quad([rel(f(ce=cE + d)) for d in axes(mf.srf_irr.cov)])
    out['srf_L'] = quad([rel(f(cl=cL + d)) for d in axes(mf.srf_rad.cov)])
    dE, dL = np.diag(alt['sd_E']), np.diag(alt['sd_Ld'])
    out['scale'] = quad([rel(f(se=sE + d)) for d in dE] + [rel(f(sl=sL + d)) for d in dL])
    pert = emod.emod_perturbations(mf.emod)
    out['emod'] = quad([k * rel(build(emod=e).meas_function(wL, wE, mean)) for _, e, k in pert])
    out['weights'] = np.abs(rel(f(ce=cE + alt['dw_E'], cl=cL + alt['dw_Ld'])))
    p0, sp = alt['p']
    sh = mf.srf_irr
    mod = srf.SRFModel(**{**sh.__dict__, 'coeffs': np.asarray(sh.coeffs) + alt['dp'],
                          'shape_par': p0 + sp})
    out['shape_p'] = np.abs(rel(build(srf_irr=mod).meas_function(wL, wE, mean)))
    out['correction'] = np.abs(rel(build(method='linear').meas_function(wL, wE, mean)))
    full = build(water='srf', o2='srf').meas_function(wL, wE, mean)
    out['not_applied'] = np.abs(rel(full))
    # E / model at E's own SRF, and what the extra smoothing to the L width would do to it
    we = wE + sE[0] + sE[1] * (wE - srfcal.LAM0) / srfcal.HALF
    y = mean / emod.emod_on_grid(mf.emod, we, mf.srf_irr)
    g = np.arange(385.0, 905.0, 0.1)
    y = np.interp(g, we, y)
    y = y / median_filter(y, size=301, mode='nearest')
    t = srftable.load_srf_table()
    k = lambda c: srftable.row_for(r['system_id'], c, r['sequence_time'], t)['fwhm_gauss_550']
    extra = np.sqrt(k('Ld') ** 2 - k('E') ** 2) / 2.3548
    fine = gaussian_filter1d(y, extra / 0.1) - y
    d = pd.DataFrame({n: np.interp(GRID, wL, v) for n, v in out.items()}).assign(
        fine=np.interp(GRID, g, fine), wave=GRID, system_id=r['system_id'],
        cal_period=r['cal_period'], sequence_time=r['sequence_time'], site=r['site_code'])
    ratio = np.nan
    if mc:
        rng = np.random.default_rng(3)
        z = [rng.multivariate_normal(m, c, MC, method='eigh') for m, c in (
            (cE, mf.srf_irr.cov), (cL, mf.srf_rad.cov), (sE, dE ** 2), (sL, dL ** 2))]
        s = np.std([rel(f(*[v[j] for v in z])) for j in range(MC)], axis=0)
        fd = quad([out[n] for n in ('srf_E', 'srf_L', 'scale')])
        b = bands(wL)['five solar lines']
        ratio = float(np.sqrt(np.mean(s[b] ** 2)) / np.sqrt(np.mean(fd[b] ** 2)))
    return d, dict(system_id=r['system_id'], cal_period=r['cal_period'], mc_ratio=ratio)


def main(argv=None):
    ap = argparse.ArgumentParser(description='uncertainty of the corrected Ed')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    q = ft.clear_sequences()
    q = q[q['system_id'].isin(ls.NARROW)].reset_index(drop=True)
    alt = alternatives(q)
    for k, d in alt.items():
        print(k, 'p %.2f +- %.2f; spread of shift, stretch: E %.3f %.3f, L %.3f %.3f nm' % (
            *d['p'], *d['sd_E'], *d['sd_Ld']))
    first = ~q.duplicated(['system_id', 'cal_period'])
    jobs = [(r, alt[(r['system_id'], r['cal_period'])], bool(m))
            for r, m in zip(q.to_dict('records'), first)]
    with get_context('spawn').Pool(a.workers) as pool:
        res = pool.map(one, jobs, chunksize=1)
    d = pd.concat([x for x, _ in res], ignore_index=True)
    mc = pd.DataFrame([x for _, x in res]).dropna()
    print(mc.to_string(index=False))
    key = ['system_id', 'cal_period', 'wave']
    fine = d.groupby(key)['fine'].median().abs().rename('fine').reset_index()
    d = d.drop(columns='fine').merge(fine, on=key)
    lin = edinterp.linear_share(GRID, edinterp.LINEAR_WATER + edinterp.LINEAR_O2)
    d['fine'] *= 1.0 - np.interp(d['wave'], GRID, lin)      # no model is used in those bands
    d['total'] = np.sqrt((d[list(ONE_SIGMA)] ** 2).sum(axis=1))
    cols = list(ONE_SIGMA) + ['total', 'correction', 'not_applied']
    rows = []
    for inst, g in [('all', d)] + list(d.groupby('system_id')):
        for b, m in bands(GRID).items():
            s = g[np.isin(g['wave'], GRID[m])]
            v = s.groupby(['system_id', 'sequence_time', 'site'])[cols].agg(
                lambda x: 100 * np.sqrt(np.mean(np.square(x))))
            rows.append(dict(system_id=inst, band=b, n=len(v), **v.median()))
    r = pd.DataFrame(rows)
    r.to_csv(CSV, index=False, float_format='%.4g')
    bin5 = 395.0 + 5 * np.floor((d['wave'] - 392.5) / 5)
    s = d.assign(bin=bin5).groupby(['system_id', 'sequence_time', 'bin'])[cols].agg(
        lambda x: 100 * np.sqrt(np.mean(np.square(x)))).groupby(['system_id', 'bin']).median()
    s.reset_index().rename(columns={'bin': 'wave'}).to_csv(SPECTRUM, index=False,
                                                           float_format='%.4g')
    print(r.to_string(index=False, float_format='%.3f'))


if __name__ == '__main__':
    main()
