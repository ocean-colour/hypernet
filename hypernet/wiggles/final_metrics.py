"""The wiggle metrics with the final table and snippet (L1A prompts, task 19).

Task 13's metrics, unchanged, on two new runs of ``phase3_recompute``:

- ``final``: the table and pattern of ``final_table``, all 224 sequences.  **In-sample**: every
  clear sequence helped to build them;
- ``holdout_ship``: the ``cal``-half table with the task 19 snippet.  Every method but
  ``product`` must equal the run gate G3 was scored on (checked first), so it gives the shipped
  ``product`` a hold-out score on the ``test`` half.

``product`` is the snippet as the processor would call it: instrument and date only.

Outputs, medians per instrument with 95 % bootstrap intervals over sequences (h = 1 nm):

- ``final_metrics.csv``: run x instrument x sequences (``all``, ``test``, ``cal``) x method:
  reduction of the excess at the five solar lines and at Ca H/K, share improved, the away ratio,
  correlation with the model irradiance, and the rms relative to ``linear`` in the bands that are
  not scored;
- ``final_metrics_diff.csv``: the reduction with ``srf``, final table against ``cal`` table, on the
  same sequences (paired), so that the in-sample gain is separated from the change of sequences.

- ``final_features.csv``: task 14's check on the shipped ``product`` with the final table: the
  683 nm peak and the four water shoulders against ``linear``, in % and, for the peak, in units
  of its scan error.

Per sequence: ``metrics.parquet`` in each run's folder.  Run from the repository root, after
``phase3_recompute --run holdout_ship`` and ``--run final``::

    python -m hypernet.wiggles.final_metrics [--workers 12] [--summary]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet.wiggles import WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import phase3_features as pf  # noqa: E402
from hypernet.wiggles import phase3_metrics as pm  # noqa: E402
from hypernet.wiggles.phase3_recompute import PHASE3, RUN_SETS  # noqa: E402

SEQ = ['system_id', 'split', 'site_code', 'sequence_time']
RUNS = ('holdout_ship', 'final')
SHOW = ('ruddick2023', 'linear_scaled', 'srf', 'product')
BANDS = ('rms_O2A', 'rms_O2B', 'rms_W720', 'rms_W820', 'rms_W936')


def path(run):
    return os.path.join(RUN_SETS[run][2], 'metrics.parquet')


def same_as_gate(ship):
    """Largest |difference| between ``holdout_ship`` and the gate G3 metrics, all methods but
    ``product``."""
    k = SEQ + ['method', 'h']
    a, b = (t[t['method'] != 'product'].set_index(k).sort_index().select_dtypes('number')
            for t in (ship, pd.read_parquet(os.path.join(PHASE3, 'metrics.parquet'))))
    assert a.index.equals(b.index)
    return float((a - b[a.columns]).abs().max().max())


def interval(v, rng, n=2000):
    v = v[np.isfinite(v)]
    if v.size == 0:
        return np.nan, np.nan, np.nan
    b = np.median(rng.choice(v, (n, v.size)), axis=1)
    return float(np.median(v)), float(np.quantile(b, 0.025)), float(np.quantile(b, 0.975))


def table(df, run):
    rng = np.random.default_rng(19)
    w = df[df['h'] == 1.0].set_index(SEQ + ['method']).unstack()
    rows = []
    for part in ('all', 'test', 'cal'):
        u = w if part == 'all' else w[w.index.get_level_values('split') == part]
        for i, g in u.groupby(level='system_id'):
            for m in SHOW:
                red = g[('red_excess_solar', m)].astype(float).values
                r = dict(run=run, part=part, system_id=i, method=m, n=len(g),
                         n_defined=int(np.isfinite(red).sum()))
                r['reduction'], r['lo'], r['hi'] = interval(red, rng)
                r['improved'] = float(np.mean(red[np.isfinite(red)] > 0))
                r['reduction_cahk'] = g[('red_excess_cahk', m)].median()
                for c in ('rms_solar', 'rms_away') + BANDS:
                    r[c.replace('rms_', 'ratio_')] = (g[(c, m)] / g[(c, 'linear')]).median()
                r['corr_model'] = g[('corr_model', m)].median()
                rows.append(r)
    return pd.DataFrame(rows)


def paired(ship, final):
    """``srf`` with the final table against the ``cal`` table, same sequences."""
    rng = np.random.default_rng(20)
    a, b = (t[(t['h'] == 1.0) & (t['method'] == 'srf') & t['system_id'].isin(pm.NARROW_E)]
            .set_index(SEQ)['red_excess_solar'].astype(float) for t in (ship, final))
    d = (b - a).rename('d').reset_index()
    rows = []
    for part in ('all', 'test', 'cal'):
        for i, g in d[(d['split'] == part) | (part == 'all')].groupby('system_id'):
            m, lo, hi = interval(g['d'].values, rng)
            k = (a.index.get_level_values('system_id') == i) & (
                (a.index.get_level_values('split') == part) | (part == 'all'))
            rows.append(dict(part=part, system_id=i, n=len(g), cal_table=a[k].median(),
                             final_table=b[k].median(), paired=m, paired_lo=lo, paired_hi=hi))
    return pd.DataFrame(rows)


def features(workers):
    m = pd.read_parquet(os.path.join(RUN_SETS['final'][2], 'manifest.parquet'))
    with get_context('spawn').Pool(workers) as pool:
        t = pd.DataFrame([r for x in pool.map(pf.one, m.to_dict('records')) for r in x])
    t = t[t['method'] == 'product']
    rows = []
    for i, g in t.groupby('system_id'):
        z = g[g['site_code'].isin(pf.PEAK_SITES)]
        d = z['d_height'].abs()
        rows.append(dict(
            system_id=i, n=len(g), n_peak=len(z),
            peak_change=100 * (d / (z['height'] - z['d_height']).abs()).median(),
            peak_over_se=(d / z['se_height']).median(), peak_over_se_max=(d / z['se_height']).max(),
            **{'shoulder_' + s: 100 * g['d_s' + s].abs().median() for s in pf.SHOULDERS}))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description='metrics with the final table and snippet')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--summary', action='store_true', help='from the existing metrics')
    a = ap.parse_args(argv)
    d = {}
    for run in RUNS:
        if not a.summary:
            pm.all_sequences(os.path.join(RUN_SETS[run][2], 'manifest.parquet'),
                             a.workers).to_parquet(path(run), index=False)
        d[run] = pd.read_parquet(path(run))
    x = same_as_gate(d['holdout_ship'])
    print('holdout_ship against the gate G3 run, all methods but product: largest difference %.1e' % x)
    assert x < 1e-6
    t = pd.concat([table(v, k) for k, v in d.items()], ignore_index=True)
    t.to_csv(os.path.join(WIGGLES_DIR, 'final_metrics.csv'), index=False, float_format='%.4g')
    p = paired(d['holdout_ship'], d['final'])
    p.to_csv(os.path.join(WIGGLES_DIR, 'final_metrics_diff.csv'), index=False, float_format='%.4g')
    ft = features(a.workers)
    ft.to_csv(os.path.join(WIGGLES_DIR, 'final_features.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    f = dict(index=False, float_format=lambda v: '%.3f' % v)
    for run, part in (('final', 'all'), ('holdout_ship', 'test')):
        print('\n%s, %s' % (run, part))
        print(t[(t['run'] == run) & (t['part'] == part)].drop(columns=['run', 'part']).to_string(**f))
    print('\nsrf, final table against cal table\n', p.to_string(**f))
    print('\nfeatures of product, final table\n', ft.to_string(**f))
    return t


if __name__ == '__main__':
    main()
