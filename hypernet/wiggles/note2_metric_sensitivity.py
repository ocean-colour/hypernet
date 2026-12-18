"""How much does gate G3 depend on the two lengths of the line excess?  Kevin Ruddick's
comment 5 on the technical note (tech-note edits, prompt 3).

The line excess is sqrt(rms_line^2 - rms_away^2) of rho_w'', where rho_w'' is the second
difference with a step ``h`` (nm, rho_w linear between pixels) and "line" means within
``half`` nm of a line (``wiggle_metrics.gate_masks``).  Gate G3 used h = 1 nm and
half = 5 nm.  Both are lengths in wavelength, not pixels.  Here: h = 0.5, 1, 2 nm and
half = 3, 5, 8 nm, nine combinations, and for each everything that decides gate G3:

- **measured** (``test`` half, the reproduced sequences of ``phase3_recompute``, nothing
  recomputed but the metric): per instrument the median reduction of the excess at the five
  solar lines for ``srf`` and ``ruddick2023`` against ``linear``, the share of sequences that
  improve, Ca H/K, the away ratio of the method the product uses, and on the E ~ L
  instruments the excess ratio ``linear_scaled`` / ``linear`` (ratio of medians);
- **predicted**: the Phase 1 twin of ``phase3_prediction``, unchanged but for the metric,
  scenario ``realistic`` only, dFWHM 0.2-0.7 nm (the narrow-E instruments lie at
  0.38-0.54).  Its reduction gives the minimum (3/4 of it, at each sequence's dFWHM) and
  its away ratio the lower away limit, exactly as in ``phase3_prediction.gate_table``;
- **the verdict**: the four checks of ``phase3_g3_numbers.verdict``;
- **the ranking** of the three methods of Table 3 per instrument (``linear`` = 0), and **the
  two groups**: the median rms_line / rms_away under ``linear`` per instrument, and whether
  every narrow-E instrument lies above every E ~ L one.

At (1 nm, +-5 nm) the measured and predicted numbers must equal the committed ones
(``phase3_vs_prediction.csv``, ``phase3_prediction.csv``); this is checked and printed.
The G3 score itself stays the one at (1 nm, +-5 nm).

Outputs: ``$OS_COLOR/hypernet/wiggles/note2/metric_sensitivity.parquet`` (per sequence);
committed ``hypernet/wiggles/note2_metric_sensitivity.csv`` (per combination x instrument),
``note2_metric_sensitivity_summary.csv`` (per combination) and
``note2_metric_sensitivity_prediction.csv`` (the twin's medians).

Delivered data are read through this script only; it prints counts and medians.  Run from
the repository root: ``python -m hypernet.wiggles.note2_metric_sensitivity [--workers 12]``.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
import itertools  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.wiggles import WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase1_prediction import METHODS as TWIN_METHODS  # noqa: E402
from hypernet.wiggles.phase1_prediction import narrower_e, retrievals  # noqa: E402
from hypernet.wiggles.phase1_twin import L_RANGE  # noqa: E402
from hypernet.wiggles.phase3_metrics import METRICS, NARROW_E  # noqa: E402
from hypernet.wiggles.phase3_prediction import (AWAY_TOL, GAIN_FRACTION, GATE,  # noqa: E402
                                                PREDICTION, line_sets)
from hypernet.wiggles.phase3_recompute import MANIFEST  # noqa: E402
from hypernet.wiggles.phase3_g3_numbers import (JUDGED_GAIN, JUDGED_HARM,  # noqa: E402
                                                MAX_EXCESS, MIN_IMPROVED)

STEPS = (0.5, 1.0, 2.0)
HALVES = (3.0, 5.0, 8.0)
COMBOS = list(itertools.product(STEPS, HALVES))
G3 = (1.0, 5.0)
METHODS = ('linear', 'linear_scaled', 'ruddick2023', 'srf')
TWIN_DFWHM = (0.2, 0.7)
MIN_DEFINED = 3
OUT = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'note2')
PER_SEQ = os.path.join(OUT, 'metric_sensitivity.parquet')
CSV = os.path.join(WIGGLES_DIR, 'note2_metric_sensitivity.csv')
SUMMARY = os.path.join(WIGGLES_DIR, 'note2_metric_sensitivity_summary.csv')
TWIN_CSV = os.path.join(WIGGLES_DIR, 'note2_metric_sensitivity_prediction.csv')
KEEP = ['site_code', 'sequence_time', 'system_id', 'cal_period', 'split']


# --- measured ----------------------------------------------------------------------

def one(r):
    """Per test sequence: excess and rms for every method and combination."""
    d = pd.read_parquet(r['path'], columns=['scan', 'wave'] + ['nosc_' + m for m in METHODS])
    d = d[(d['scan'] == -1) & d['wave'].between(*L_RANGE)]
    w = d['wave'].values
    rows = []
    for h, half in COMBOS:
        g = wm.gate_masks(w, half)
        for m in METHODS:
            d2 = wm.second_difference(w, d['nosc_' + m].values.astype(float), h)
            out = dict({k: r[k] for k in KEEP}, h=h, half=half, method=m)
            for n in ('solar', 'cahk'):
                out['rms_' + n], out['rms_away'], out['excess_' + n] = wm.rms_in_out(
                    d2, g[n], g['away'])
            rows.append(out)
    return rows


def measured(workers):
    man = pd.read_parquet(MANIFEST)
    man = man[man['reproduced'] & (man['split'] == 'test')]
    with get_context('spawn').Pool(workers) as pool:
        df = pd.DataFrame([x for rows in pool.map(one, man.to_dict('records')) for x in rows])
    os.makedirs(OUT, exist_ok=True)
    df.to_parquet(PER_SEQ)
    return df


# --- predicted (the Phase 1 twin) ---------------------------------------------------

def realistic_near(sL, told):
    """The twin's E SRFs, only for the ``realistic`` scenario (told = 0.05) and dFWHM near the
    narrow-E instruments; the other scenarios get none and cost nothing."""
    if abs(told - 0.05) > 1e-9:
        return []
    return [x for x in narrower_e(sL, told) if TWIN_DFWHM[0] <= x[0] <= TWIN_DFWHM[1]]


def twin_scene(i):
    meta, wave, _, _, gen = retrievals(i, i, e_srfs=realistic_near)
    rows = []
    for sc, d, rho in gen:
        for h, half in COMBOS:
            sets, away = line_sets(wave, half)
            d2 = {m: wm.second_difference(wave, rho[m], h) for m in TWIN_METHODS}
            for n in ('solar', 'cahk'):
                lin = wm.rms_in_out(d2['linear'], sets[n], away)
                for m in TWIN_METHODS:
                    a, b, e = wm.rms_in_out(d2[m], sets[n], away)
                    rows.append(dict(scene=meta['scene'], scenario=sc, dfwhm=d, h=h, half=half,
                                     method=m, line=n, excess=e,
                                     reduction=1 - e / lin[2] if lin[2] > 0 else np.nan,
                                     away_ratio=b / lin[1]))
    return rows


def predicted(workers):
    from hypernet import twin
    n = len(twin.load_fields()['name'])
    with get_context('spawn').Pool(workers) as pool:
        df = pd.DataFrame([x for rows in pool.map(twin_scene, range(n)) for x in rows])
    k = ['scenario', 'dfwhm', 'h', 'half', 'method', 'line']
    p = df.groupby(k)[['excess', 'reduction', 'away_ratio']].median()
    p['n'] = df.groupby(k)['reduction'].count()
    return p.reset_index()


def at(pred, dfwhm, h, half, method, line, col):
    q = pred[(pred['h'] == h) & (pred['half'] == half) & (pred['method'] == method) &
             (pred['line'] == line)].sort_values('dfwhm')
    return float(np.interp(dfwhm, q['dfwhm'], q[col]))


# --- the verdict per combination ------------------------------------------------------

def verdicts(df, pred):
    gate = pd.read_csv(GATE).set_index(['system_id', 'cal_period'])
    w = df.set_index(['h', 'half', 'system_id', 'cal_period', 'site_code', 'sequence_time',
                      'method'])[['excess_solar', 'excess_cahk', 'rms_solar', 'rms_away']].unstack('method')
    rows = []
    for (h, half, i), g in w.groupby(level=['h', 'half', 'system_id']):
        per = g.index.get_level_values('cal_period')
        narrow = i in NARROW_E
        e0 = g[('excess_solar', 'linear')].values
        ok = e0 > 0
        r = dict(h=h, half=half, system_id=i, group='narrow E' if narrow else 'E ~ L', n=len(g),
                 n_defined=int(ok.sum()),
                 line_over_away=float(np.median(g[('rms_solar', 'linear')] / g[('rms_away', 'linear')])))
        for m in ('ruddick2023', 'srf', 'linear_scaled'):
            red = 1 - g[('excess_solar', m)].values[ok] / e0[ok]
            r['red_' + m] = float(np.median(red)) if ok.sum() >= MIN_DEFINED else np.nan
            if m == 'srf':
                r['improved'] = float((red > 0).mean()) if ok.sum() else np.nan
            c0, c1 = g[('excess_cahk', 'linear')].values, g[('excess_cahk', m)].values
            r['red_cahk_' + m] = float(np.median(1 - c1[c0 > 0] / c0[c0 > 0])) if (c0 > 0).sum() >= MIN_DEFINED else np.nan
        e0m = np.median(e0)
        r['excess_ratio_linear_scaled'] = (float(np.median(g[('excess_solar', 'linear_scaled')]) / e0m)
                                           if e0m > 0 else np.nan)
        prod = 'srf' if narrow else 'linear_scaled'
        r['away_ratio'] = float(np.median(g[('rms_away', prod)] / g[('rms_away', 'linear')]))
        dfw = np.array([gate.loc[(i, k), 'delta_fwhm'] for k in per])
        if narrow:
            r['predicted'] = float(np.mean([at(pred, d, h, half, 'srf', 'solar', 'reduction') for d in dfw]))
            r['minimum'] = GAIN_FRACTION * r['predicted']
            r['min_away'] = float(np.mean([at(pred, d, h, half, 'srf', 'solar', 'away_ratio')
                                           for d in dfw])) - AWAY_TOL
            r['gain'] = bool(r['red_srf'] >= r['minimum'])
            r['most'] = bool(r['improved'] >= MIN_IMPROVED)
        else:
            r['min_away'] = 1.0 - AWAY_TOL
            x = r['excess_ratio_linear_scaled']
            r['no_harm'] = bool(x <= MAX_EXCESS) if np.isfinite(x) else None   # undefined: no check
        r['max_away'] = 1.0 + AWAY_TOL
        r['away'] = bool(r['min_away'] <= r['away_ratio'] <= r['max_away'])
        r['judged'] = i in JUDGED_GAIN + JUDGED_HARM
        r['passed'] = all(r[k] for k in ('gain', 'most', 'no_harm', 'away') if r.get(k) is not None)
        red = {'linear': 0.0, 'ruddick2023': r['red_ruddick2023'], 'srf': r['red_srf']}
        r['ranking'] = ' > '.join(sorted(red, key=lambda k: -red[k]))
        rows.append(r)
    return pd.DataFrame(rows)


def summary(v):
    """Per combination.  The ranking is judged on the narrow-E instruments only: on the E ~ L
    ones all three methods stay near zero and their order is noise."""
    ref = v[(v['h'] == G3[0]) & (v['half'] == G3[1])].set_index('system_id')
    rows = []
    for (h, half), g in v.groupby(['h', 'half']):
        g = g.set_index('system_id')
        nar, alike = g[g['group'] == 'narrow E'], g[g['group'] == 'E ~ L']
        harm = [i for i in JUDGED_HARM]
        rows.append(dict(
            h=h, half=half,
            gain_122302=bool(g.loc['HYPSTAR_122302', 'gain']),
            gain_122304=bool(g.loc['HYPSTAR_122304', 'gain']),
            most_narrow=bool(nar.loc[list(JUDGED_GAIN), 'most'].all()),
            away_all=bool(g.loc[list(JUDGED_GAIN) + harm, 'away'].all()),
            no_harm_fails=', '.join(i[-6:] for i in harm if g.loc[i, 'no_harm'] is False),
            no_harm_undefined=', '.join(i[-6:] for i in harm if g.loc[i, 'no_harm'] is None),
            verdicts_as_g3=bool((g.loc[list(JUDGED_GAIN) + harm, 'passed'] ==
                                 ref.loc[list(JUDGED_GAIN) + harm, 'passed']).all()),
            ranking_narrow_as_g3=bool((nar['ranking'] == ref.loc[nar.index, 'ranking']).all()),
            ranking_narrow=', '.join(sorted(set(nar['ranking']))),
            groups_apart=bool(nar['line_over_away'].min() > alike['line_over_away'].max()),
            narrow_min_line_over_away=nar['line_over_away'].min(),
            alike_max_line_over_away=alike['line_over_away'].max(),
            red_srf_122302=g.loc['HYPSTAR_122302', 'red_srf'],
            min_122302=g.loc['HYPSTAR_122302', 'minimum'],
            red_srf_122304=g.loc['HYPSTAR_122304', 'red_srf'],
            min_122304=g.loc['HYPSTAR_122304', 'minimum'],
            red_srf_120242=g.loc['HYPSTAR_120242', 'red_srf'],
            red_ruddick_narrow_max=nar['red_ruddick2023'].max(),
            red_ruddick_narrow_min=nar['red_ruddick2023'].min(),
            red_srf_alike_min=alike['red_srf'].min(), red_srf_alike_max=alike['red_srf'].max()))
    return pd.DataFrame(rows)


def check_reproduction(v, pred):
    """At (1, 5): against the committed phase3_vs_prediction and phase3_prediction."""
    c = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase3_vs_prediction.csv'))
    c = c[(c['half'] == 'test') & (c['line'] == 'solar')].set_index(['system_id', 'method'])
    g = v[(v['h'] == G3[0]) & (v['half'] == G3[1])].set_index('system_id')
    dm = max(abs(g.loc[i, 'red_' + m] - c.loc[(i, m), 'measured'])
             for i in g.index for m in ('srf', 'ruddick2023') if np.isfinite(g.loc[i, 'red_' + m]))
    dmin = max(abs(g.loc[i, 'minimum'] - c.loc[(i, 'srf'), 'minimum']) for i in NARROW_E)
    p0 = pd.read_csv(PREDICTION)
    p0 = p0[(p0['scenario'] == 'realistic') & (p0['h'] == 1.0) & p0['line'].isin(['solar', 'cahk'])]
    p1 = pred[(pred['h'] == G3[0]) & (pred['half'] == G3[1])]
    j = p1.merge(p0, on=['scenario', 'dfwhm', 'method', 'line'], suffixes=('', '_0'))
    dp = (j['reduction'] - j['reduction_0']).abs().max()
    m0 = pd.read_parquet(METRICS)
    m0 = m0[(m0['h'] == 1.0) & (m0['split'] == 'test')]
    print('reproduction at (1 nm, +-5 nm): measured reduction max |diff| %.2g, minimum %.2g, '
          'twin reduction %.2g (%d rows); %d test sequences (committed %d)' % (
              dm, dmin, dp, len(j), v.loc[(v['h'] == 1) & (v['half'] == 5), 'n'].sum(),
              m0[m0['method'] == 'linear'].shape[0]))
    return max(dm, dmin, dp)


def main(argv=None):
    ap = argparse.ArgumentParser(description='gate G3 against the step and window of the line excess')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--reuse', action='store_true', help='read the per-sequence parquet and twin CSV')
    a = ap.parse_args(argv)
    if a.reuse:
        df, pred = pd.read_parquet(PER_SEQ), pd.read_csv(TWIN_CSV)
    else:
        df = measured(a.workers)
        pred = predicted(a.workers)
        pred.to_csv(TWIN_CSV, index=False, float_format='%.4g')
    v = verdicts(df, pred)
    s = summary(v)
    v.to_csv(CSV, index=False, float_format='%.4g')
    s.to_csv(SUMMARY, index=False, float_format='%.4g')
    check_reproduction(v, pred)
    from hypernet import twin
    gr = twin.load_grids()
    sp = [np.median(np.diff(x[(x > 400) & (x < 700)])) for k, x in gr.items() if k.startswith('grid_L')]
    print('L pixel spacing, 400-700 nm, median per instrument: %.3f to %.3f nm' % (min(sp), max(sp)))
    pd.set_option('display.width', 250, 'display.max_columns', 40)
    show = ['h', 'half', 'system_id', 'n_defined', 'red_srf', 'minimum', 'improved', 'red_ruddick2023',
            'red_cahk_srf', 'excess_ratio_linear_scaled', 'away_ratio', 'min_away', 'line_over_away',
            'passed', 'ranking']
    print(v[show].to_string(index=False, float_format='%.3f'))
    print(s.T.to_string(float_format='%.3f'))


if __name__ == '__main__':
    main()
