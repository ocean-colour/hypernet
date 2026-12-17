"""Phase 3, recomputing rho_w with each Ed interpolation (L1A prompts, task 12).

For each of the 224 delivered sequences, from L1A_IRR, with everything else as delivered:

1. **E per series** (the processor's L1B): the mean over the scans without one of
   :data:`L1B_FLAGS`.
2. **Ed on the L grid**, per series, with each method below.  The drop-in snippet
   (``InterpolationWavSRF``) does it, so what is tested is what we would ship.
3. **In time** to each water scan, as the processor: Ed / cos(SZA) linear between the two
   series (held outside them), times the scan's cos(SZA).  The delivered scans of one water
   series all carry the same time, so in practice Ed is one spectrum per sequence.
4. ``nosc`` = pi Lw / Ed_L with the delivered L1C ``water_leaving_radiance`` (it does not
   contain Ed); ``refl`` = ``nosc`` - epsilon, epsilon recomputed from ``nosc`` at 780 and
   870 nm (Setup #0, question 1).
5. **L2A**: the plain mean over the scans without one of :data:`L2A_FLAGS`.

Methods (columns ``ed_<m>``, ``nosc_<m>``, ``refl_<m>``):

============== ==================================================================
linear         the processor's: no wavelength correction.  The baseline
linear_scaled  linear, with the wavelength scales of E and L corrected.  Not shipped: gate
               G3 dropped it where the table says ``linear``
ruddick2023    eq. 14 of the paper, with scales; water vapour 15 mm
srf            this work, with scales; water vapour 15 mm.  On every instrument
*_pwv          the same two with the sequence's fitted water vapour (task 9)
*_period       ``linear_scaled`` and ``srf`` with the period-median scales of the
               table, which is the snippet's default when it is given no scale
product        what the snippet gives when only the instrument and date are passed:
               ``linear`` where the table says so; else ``srf`` with the table's scales,
               joined to linear interpolation in the water bands and O2-A / O2-B
               (``edinterp.linear_share``)
============== ==================================================================

The other methods have no bands set to linear.  Until task 19 ``product`` was
``linear_scaled`` where the table says ``linear``, with hard edges and the sequence's own scale;
the committed Phase 3 tables of tasks 12-18 hold that version.

SRFs, methods and period scales come from ``hypernet/data/srf_table_cal.csv``, so ``test``
sequences took no part in them (``--run holdout``).  ``--run final`` uses the final table and
pattern of task 19, and every sequence is in-sample.  Except in ``*_period``, the scale is the sequence's own fit
(window offsets of task 3, pattern ``wavescale_window_pattern_cal.csv`` removed) if its error
is <= 0.03 nm, else the period median (``srfcal.scale_or_fallback``), for E and L apart.  The
model irradiance is ``emod.emod_for`` (SZA to 5 deg), as in the snippet.

**Reproduction** (Setup #0, question 1).  ``linear`` must give the delivered product back:
Ed_L to 1e-4 over 400-900 nm, and rho_w'' (second difference, h = 1 nm, L2A) with an rms
difference below 1 % of its own rms.  ``reproduced`` applies the first as an rms after removing
one flat factor per scan (``ed_sd``; Q&A Task 12, question 1), which cannot make wiggles.
``ed_rms`` keeps the factor in; ``ed_max`` is the largest single difference.  Sequences that
fail are not scored.

Outputs: ``$OS_COLOR/hypernet/wiggles/phase3/rhow/<site>_<time>.parquet`` (``scan`` -1: the
L2A average; 0-5: the water scans), ``phase3/manifest.parquet``, and the committed
``hypernet/wiggles/phase3_recompute.csv`` (per request row).  Other runs write to the folder of
:data:`RUN_SETS` and no CSV.  Run from the repository root::

    python -m hypernet.wiggles.phase3_recompute [--run holdout] [--workers 12] [--summary]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import emod, srfcal, srftable, whn_l1a  # noqa: E402
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF  # noqa: E402
from hypernet.wiggles import DATA_DIR, OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase1_twin import second_diff  # noqa: E402

PHASE3 = os.path.join(os.path.dirname(OUT), 'phase3')
RHOW = os.path.join(PHASE3, 'rhow')
MANIFEST = os.path.join(PHASE3, 'manifest.parquet')
TABLE_CAL = os.path.join(DATA_DIR, 'srf_table_cal.csv')
PATTERN_CAL = os.path.join(DATA_DIR, 'wavescale_window_pattern_cal.csv')
TABLE_FINAL = os.path.join(DATA_DIR, 'srf_table.csv')
PATTERN_FINAL = os.path.join(DATA_DIR, 'wavescale_window_pattern.csv')
#: name: (SRF table, window pattern, output folder).  ``holdout_ship`` is ``holdout`` with the
#: task 19 snippet, kept apart from the files gate G3 was scored on.
RUN_SETS = {'holdout': (TABLE_CAL, PATTERN_CAL, PHASE3),
            'holdout_ship': (TABLE_CAL, PATTERN_CAL, PHASE3 + '_holdout_ship'),
            'final': (TABLE_FINAL, PATTERN_FINAL, PHASE3 + '_final')}
NONE = dict(shift=0.0, stretch=0.0)
#: name: (snippet method, scale: None / 'seq' / 'period', water vapour fitted?)
RUNS = {'linear': ('linear', None, False), 'linear_scaled': ('linear', 'seq', False),
        'ruddick2023': ('ruddick2023', 'seq', False), 'srf': ('srf', 'seq', False),
        'ruddick2023_pwv': ('ruddick2023', 'seq', True), 'srf_pwv': ('srf', 'seq', True),
        'linear_period': ('linear', 'period', False), 'srf_period': ('srf', 'period', False)}
METHODS = tuple(RUNS) + ('product',)
PWV_DEFAULT = 15.0
ALPHA = 1.0 / 0.523                      # similarity_alpha, processor_water_defaults.config
SIM = (780.0, 870.0)
#: ``quality_flag`` bits, in the order of the files' ``flag_meanings``
FLAG_BIT = {n: i for i, n in enumerate(
    'lon_default lat_default pt_ref_invalid bad_pointing outliers L0_threshold L0_discontinuity '
    'dark_masked half_of_scans_masked not_enough_dark_scans not_enough_rad_scans '
    'not_enough_irr_scans series_missing vza_irradiance no_clear_sky_irradiance '
    'variable_irradiance half_of_uncertainties_too_big single_irradiance_used '
    'no_clear_sky_sequence single_skyradiance_used lu_eq_missing rhof_angle_missing rhof_default '
    'temp_variability_irr temp_variability_rad min_nbred min_nbrlu min_nbrlsky def_wind_flag '
    'simil_fail'.split())}
L1B_FLAGS = ('outliers', 'L0_threshold', 'L0_discontinuity', 'bad_pointing')
L2A_FLAGS = L1B_FLAGS + ('rhof_angle_missing', 'temp_variability_irr', 'temp_variability_rad')
TOL_ED, TOL_D2 = 1e-4, 0.01
BAND = (400.0, 900.0)


def unflagged(quality_flag, names):
    bits = sum(1 << FLAG_BIT[n] for n in names)
    return (np.asarray(quality_flag).astype(np.int64) & bits) == 0


def series_average(irr):
    """The processor's L1B irradiance: (E (n_E, n_series), time, sza), ordered in time."""
    ok = unflagged(irr['quality_flag'], L1B_FLAGS)
    ids = [i for i in np.unique(irr['series_id']) if np.any(ok & (irr['series_id'] == i))]
    k = [ok & (irr['series_id'] == i) for i in ids]
    E = np.stack([irr['scans'][:, m].mean(axis=1) for m in k], axis=1)
    t = np.array([np.mean(irr['time'][m]) for m in k], dtype=float)
    z = np.array([np.mean(irr['sza'][m]) for m in k], dtype=float)
    o = np.argsort(t)
    return E[:, o], t[o], z[o]


def in_time(E, t, sza, t_out, sza_out):
    """Processor's InterpolationTimeLinearCoscorrected: (n, n_series) to (n, n_scan)."""
    x = E / np.cos(np.radians(sza))
    if t.size == 1:
        out = np.repeat(x, len(t_out), axis=1)
    else:
        j = np.clip(np.searchsorted(t, t_out), 1, t.size - 1)
        w = np.clip((t_out - t[j - 1]) / (t[j] - t[j - 1]), 0.0, 1.0)
        out = x[:, j - 1] * (1.0 - w) + x[:, j] * w
    return out * np.cos(np.radians(sza_out))


def reflectance(Lw, Ed, wave):
    """(nosc, refl, epsilon) per scan: the processor's WaterNetworkProtocol."""
    nosc = np.pi * Lw / Ed
    i, j = (int(np.argmin(np.abs(wave - x))) for x in SIM)
    eps = (ALPHA * nosc[j] - nosc[i]) / (ALPHA - 1.0)
    return nosc, nosc - eps, eps


def ed_methods(wE, E, wL, system_id, date, sza, scales, table, pwv):
    """{method: Ed on the L grid (n_L, n_series)}, and the table's method."""
    out = {}
    for name, (method, scale, fitted) in RUNS.items():
        mf = InterpolationWavSRF()
        kw = {}
        if scale is None:
            kw = dict(scale_irr=NONE, scale_rad=NONE)
        elif scale == 'seq':
            kw = dict(scale_irr=scales['E'], scale_rad=scales['Ld'])
        else:                            # explicit: the snippet scales ``srf`` only
            kw = dict(scale_irr=srftable.scale_for(system_id, 'E', date, table),
                      scale_rad=srftable.scale_for(system_id, 'Ld', date, table))
        if method != 'linear':
            kw['emod'] = emod.emod_for(sza, pwv if fitted else PWV_DEFAULT, pwv_exact=fitted)
        mf.setup(sza, 'w', wE, system_id, date, method=method, table=table,
                 water='srf', o2='srf', **kw)
        out[name] = mf.meas_function(wL, wE, E)
    mf = InterpolationWavSRF()
    mf.setup(sza, 'w', wE, system_id, date, table=table)
    out['product'] = mf.meas_function(wL, wE, E)
    return out, mf.method


def _rms(x):
    return float(np.sqrt(np.nanmean(np.square(x))))


def recompute(irr, l1c, system_id, date, scales, table, pwv):
    """Returns (dict method -> {'ed', 'nosc', 'refl', 'eps'} with arrays per scan, chosen
    method, unflagged water scans)."""
    E, t, z = series_average(irr)
    eds, chosen = ed_methods(irr['wave'], E, l1c['wave'], system_id, date,
                             float(np.nanmean(irr['sza'])), scales, table, pwv)
    res = {}
    for m, x in eds.items():
        ed = in_time(x, t, z, l1c['time'].astype(float), l1c['sza'])
        nosc, refl, eps = reflectance(l1c['water_leaving_radiance'], ed, l1c['wave'])
        res[m] = dict(ed=ed, nosc=nosc, refl=refl, eps=eps)
    return res, chosen, unflagged(l1c['quality_flag'], L2A_FLAGS)


def check(res, ok, l1c, l2a):
    """``linear`` against the delivered L1C and L2A."""
    w = l1c['wave']
    b = (w >= BAND[0]) & (w <= BAND[1])
    r = res['linear']
    d = r['ed'][b] / l1c['irradiance'][b] - 1.0
    n, n0 = r['nosc'][:, ok].mean(axis=1), l2a['reflectance_nosc'][:, 0]
    a = second_diff(w, n0, 1.0)[b]
    out = dict(ed_max=float(np.abs(d).max()), ed_rms=max(_rms(d[:, k]) for k in range(d.shape[1])),
               ed_mean=float(d.mean()), ed_sd=float(d.std(axis=0).max()),
               d2_rel=_rms(second_diff(w, n, 1.0)[b] - a) / _rms(a),
               d2_rel_scan=max(_rms((second_diff(w, r['nosc'][:, k], 1.0) - second_diff(
                   w, l1c['reflectance_nosc'][:, k], 1.0))[b]) / _rms(second_diff(
                       w, l1c['reflectance_nosc'][:, k], 1.0)[b]) for k in range(d.shape[1])),
               nosc_rms=_rms(n[b] / n0[b] - 1.0),
               refl_max=float(np.abs(r['refl'][:, ok].mean(axis=1) -
                                     l2a['reflectance'][:, 0])[b].max()),
               eps_max=float(np.abs(r['eps'] - l1c['epsilon']).max()),
               n_valid=int(ok.sum()), n_valid_l2a=int(l2a['n_valid_scans'][0]))
    out['reproduced'] = bool(out['ed_sd'] <= TOL_ED and out['d2_rel'] < TOL_D2 and
                             out['n_valid'] == out['n_valid_l2a'])
    return out


def to_frame(res, ok, l1c, l2a):
    w = l1c['wave']
    parts = []
    for s in [-1] + list(range(l1c['n'])):
        take = (lambda x: x[:, ok].mean(axis=1)) if s < 0 else (lambda x: x[:, s])
        d = dict(scan=np.full(w.size, s, np.int8), wave=w)
        for m, r in res.items():
            d.update({k + '_' + m: take(r[k]).astype(np.float32) for k in ('ed', 'nosc', 'refl')})
        src = l2a if s < 0 else l1c
        j = 0 if s < 0 else s
        d.update(nosc_delivered=src['reflectance_nosc'][:, j],
                 refl_delivered=src['reflectance'][:, j],
                 lw=take(l1c['water_leaving_radiance']), lu=take(l1c['upwelling_radiance']),
                 ld=take(l1c['downwelling_radiance']), rhof=float(np.mean(l1c['rhof'][ok]))
                 if s < 0 else float(l1c['rhof'][s]))
        parts.append(pd.DataFrame(d))
    return pd.concat(parts, ignore_index=True)


def one(a):
    r, scales, flags, pwv, run = a
    table = srftable.load_srf_table(RUN_SETS[run][0])
    irr, l1c, l2a = (whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1c(r['L1C_ALL']),
                     whn_l1a.load_l2a(r['L2A_REF']))
    date = r['sequence_time']
    assert srftable.row_for(r['system_id'], 'E', date, table)['cal_period'] == r['cal_period']
    res, chosen, ok = recompute(irr, l1c, r['system_id'], date, scales, table, pwv)
    path = os.path.join(RUN_SETS[run][2], 'rhow', '%s_%s.parquet' % (r['site_code'], date))
    to_frame(res, ok, l1c, l2a).to_parquet(path, index=False)
    d = {k: r[k] for k in ('row', 'priority', 'site_code', 'sequence_time', 'system_id',
                           'cal_period', 'split', 'in_table', 'sky', 'ld_ed_750', 'sza_l1a',
                           'water_type', 'month')}
    d.update(path=path, srf_table=RUN_SETS[run][0], table_method=chosen, pwv=pwv, **flags)
    for c in ('E', 'Ld'):
        d.update({'shift_' + c: scales[c]['shift'], 'stretch_' + c: scales[c]['stretch']})
    d.update(check(res, ok, l1c, l2a))
    w = l1c['wave']
    b = (w >= 400) & (w <= 700)
    for m in METHODS:                   # how far each method moves Ed; no rho_w'' is scored here
        x = res[m]['ed'][b, 0] / res['linear']['ed'][b, 0] - 1.0
        d['ed_change_' + m] = float(np.std(x))
        d['finite_' + m] = bool(np.isfinite(res[m]['refl']).all())
        d['eps_' + m] = float(np.mean(res[m]['eps'][ok]))
    return d


def jobs(run='holdout'):
    """One (row, scales, sources, pwv, run) per sequence."""
    q = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    q = q[q['split'].isin(['cal', 'test'])].reset_index(drop=True)
    t = pd.read_parquet(os.path.join(OUT, 'scale_windows.parquet'))
    t = {k: g for k, g in t.groupby(['site_code', 'sequence_time', 'channel'])}
    pwv = pd.read_csv(os.path.join(WIGGLES_DIR, 'l1a_pwv.csv')).set_index(
        ['site_code', 'sequence_time'])
    pat = srfcal.load_window_pattern(RUN_SETS[run][1])
    table = srftable.load_srf_table(RUN_SETS[run][0])
    out = []
    for r in q.to_dict('records'):
        k = (r['site_code'], r['sequence_time'])
        scales, flags = {}, {}
        for c in ('E', 'Ld'):
            fit = srfcal.scale_from_windows(t[k + (c,)], pat)
            fb = srftable.scale_for(r['system_id'], c, r['sequence_time'], table)
            scales[c], flags['scale_src_' + c] = srfcal.scale_or_fallback(fit, fb)
        p = pwv.loc[k]
        flags['pwv_ok'] = bool(p['ok'])
        out.append((r, scales, flags, float(p['pwv']), run))
    return out


def summary(m):
    """Per request row: the reproduction, the scales, and how far Ed moves (%, sd over
    400-700 nm of Ed / Ed_linear, ``cal`` half)."""
    rows = []
    for row, g in m.groupby('row'):
        c = g[g['split'] == 'cal']
        rows.append(dict(
            row=row, method=g['table_method'].iloc[0], n=len(g), n_test=int((g['split'] == 'test').sum()),
            reproduced=int(g['reproduced'].sum()), ed_rms_med=g['ed_rms'].median(),
            ed_rms_max=g['ed_rms'].max(), ed_max=g['ed_max'].max(),
            n_ed_max_above=int((g['ed_max'] > TOL_ED).sum()), d2_rel_med=g['d2_rel'].median(),
            d2_rel_max=g['d2_rel'].max(), refl_max=g['refl_max'].max(),
            own_scale_E=(g['scale_src_E'] == 'sequence').mean(),
            own_scale_Ld=(g['scale_src_Ld'] == 'sequence').mean(),
            **{'ed_change_' + k: 100 * c['ed_change_' + k].median() for k in METHODS[1:]}))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description='rho_w with each Ed interpolation')
    ap.add_argument('--run', choices=list(RUN_SETS), default='holdout')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--summary', action='store_true', help='from the existing manifest')
    a = ap.parse_args(argv)
    folder = RUN_SETS[a.run][2]
    manifest = os.path.join(folder, 'manifest.parquet')
    if a.summary:
        m = pd.read_parquet(manifest)
    else:
        os.makedirs(os.path.join(folder, 'rhow'), exist_ok=True)
        with get_context('spawn').Pool(a.workers) as pool:
            m = pd.DataFrame(pool.map(one, jobs(a.run), chunksize=1))
        m.to_parquet(manifest, index=False)
    s = summary(m)
    if a.run == 'holdout':
        s.to_csv(os.path.join(WIGGLES_DIR, 'phase3_recompute.csv'), index=False,
                 float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    print(s.to_string(index=False, float_format='%.3g'))
    print('%d sequences; reproduced %d; largest Ed difference: rms %.2e, single pixel %.2e (%d '
          'sequences above %.0e); rho_w\'\': %.2e of its rms (one scan: %.2e); reflectance %.1e; '
          'epsilon %.1e' % (len(m), m['reproduced'].sum(), m['ed_rms'].max(), m['ed_max'].max(),
                            (m['ed_max'] > TOL_ED).sum(), TOL_ED, m['d2_rel'].max(),
                            m['d2_rel_scan'].max(), m['refl_max'].max(), m['eps_max'].max()))
    print('flat part of the Ed difference: |mean| median %.1e; rest (sd): median %.1e, max %.1e' % (
        m['ed_mean'].abs().median(), m['ed_sd'].median(), m['ed_sd'].max()))
    print('all finite:', bool(m[['finite_' + k for k in METHODS]].values.all()),
          ' water vapour fits ok:', int(m['pwv_ok'].sum()))
    print(m.groupby(['split', 'sky']).size().unstack().to_string())
    return m


if __name__ == '__main__':
    main()
