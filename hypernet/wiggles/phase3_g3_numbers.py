"""Gate G3: the fixed criteria against the committed Phase 3 results (L1A prompts, task 18).

Nothing is measured here.  The checks are those of Q&A Setup #0 (question 8) and Setup #0b
(question 1), on the ``test`` half at h = 1 nm:

- ``gain``: the median reduction of the excess with ``srf`` is at least 3/4 of the prediction;
- ``most``: at least 80 % of the sequences improve;
- ``no_harm``: the median excess under ``linear_scaled`` is at most 1.05 of ``linear``;
- ``away``: the rms away from the lines stays within its limits.

``rms_ratio`` (the line-region rms under ``linear_scaled`` relative to ``linear``) and
``reachable`` (the floor of task 17) were chosen after seeing the data and decide nothing here.

Also what the fitted water vapour buys: the rms of rho_w'' in the water regions with ``srf_pwv``
relative to ``srf``, and both relative to ``linear``.

And what the wavelength scale alone buys on the E = L instruments (``linear_scaled`` against
``linear``), and the correlations with Ed''/Ed per instrument.

Outputs: ``hypernet/wiggles/phase3_g3_numbers.csv``, ``phase3_g3_pwv.csv``,
``phase3_g3_scale.csv`` and ``phase3_g3_corr.csv``.  Run from the repository root: ``python -m hypernet.wiggles.phase3_g3_numbers``.
"""
import os

import numpy as np
import pandas as pd

from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.phase3_metrics import METRICS, NARROW_E

JUDGED_GAIN = ('HYPSTAR_122302', 'HYPSTAR_122304')
JUDGED_HARM = ('HYPSTAR_121222', 'HYPSTAR_121231', 'HYPSTAR_122305')
MIN_IMPROVED, MAX_EXCESS = 0.80, 1.05


def read(name):
    return pd.read_csv(os.path.join(WIGGLES_DIR, 'phase3_%s.csv' % name))


def verdict(cmp, per, away, fl):
    """One row per instrument; True / False per check, None where it does not apply."""
    c = cmp[(cmp['half'] == 'test') & (cmp['line'] == 'solar') &
            (cmp['method'] == 'srf')].set_index('system_id')
    p = per[(per['split'] == 'test') & (per['cal_period'] == 'all') &
            (per['method'] == 'linear_scaled')].set_index('system_id')
    a = away[away['split'] == 'test'].set_index('system_id')
    f = fl[fl['half'] == 'both'].set_index('system_id')
    rows = []
    for i in c.index:
        r = dict(system_id=i, judged=i in JUDGED_GAIN + JUDGED_HARM, n=int(c.loc[i, 'n']),
                 away_ratio=a.loc[i, 'away_ratio'], min_away=a.loc[i, 'min_away'],
                 max_away=a.loc[i, 'max_away'], away=bool(a.loc[i, 'ok']))
        if i in NARROW_E:
            r.update({k: c.loc[i, k] for k in ('measured', 'lo', 'hi', 'predicted', 'minimum',
                                               'improved', 'n_defined')},
                     reachable=f['reachable'].get(i, np.nan),
                     gain=bool(c.loc[i, 'measured'] >= c.loc[i, 'minimum']),
                     most=bool(c.loc[i, 'improved'] >= MIN_IMPROVED))
        else:
            r.update(excess_ratio=p.loc[i, 'excess_ratio'], excess_lo=p.loc[i, 'excess_ratio_lo'],
                     excess_hi=p.loc[i, 'excess_ratio_hi'], rms_ratio=p.loc[i, 'rms_ratio'],
                     no_harm=bool(p.loc[i, 'excess_ratio'] <= MAX_EXCESS))
        checks = [r[k] for k in ('gain', 'most', 'no_harm', 'away') if k in r]
        rows.append(dict(r, passed=all(checks)))
    return pd.DataFrame(rows)


def water_vapour(m):
    """Median rms ratios in the water regions, narrow-E instruments."""
    m = m[(m['h'] == 1.0) & m['system_id'].isin(NARROW_E)]
    t = m.set_index(['system_id', 'split', 'site_code', 'sequence_time', 'method'])[
        ['rms_W720', 'rms_W820', 'rms_W936', 'rms_solar']].unstack()
    rows = []
    for half in ('test', 'both'):
        q = t if half == 'both' else t.xs('test', level='split', drop_level=False)
        for c in ('rms_W720', 'rms_W820', 'rms_W936', 'rms_solar'):
            x = q[c]
            v = x['srf_pwv'] / x['srf']
            rows.append(dict(half=half, region=c[4:], n=len(x), srf=(x['srf'] / x['linear']).median(),
                             srf_pwv=(x['srf_pwv'] / x['linear']).median(), pwv_over_srf=v.median(),
                             q05=v.quantile(0.05), q95=v.quantile(0.95), improved=(v < 1).mean()))
    return pd.DataFrame(rows)


def scale_only(m, n_boot=2000):
    """What ``linear_scaled`` does to the line-region rms on the E = L instruments."""
    m = m[(m['h'] == 1.0) & ~m['system_id'].isin(NARROW_E)]
    t = m.set_index(['system_id', 'split', 'site_code', 'sequence_time', 'method'])[
        'rms_solar'].unstack()
    r = (t['linear_scaled'] / t['linear']).rename('r').reset_index()
    rng = np.random.default_rng(0)
    rows = []
    for half in ('test', 'cal', 'both'):
        for i, g in r[r['split'].eq(half) | (half == 'both')].groupby('system_id'):
            v = g['r'].to_numpy()
            b = np.median(rng.choice(v, (n_boot, v.size)), axis=1)
            rows.append(dict(half=half, system_id=i, n=v.size, rms_ratio=np.median(v),
                             lo=np.quantile(b, 0.025), hi=np.quantile(b, 0.975),
                             n_lower=int((v < 1).sum()), max_ratio=v.max()))
    return pd.DataFrame(rows)


def correlations(m):
    """Median correlation of rho_w'' with Ed''/Ed, 400-700 nm, ``test`` half."""
    m = m[(m['h'] == 1.0) & (m['split'] == 'test') &
          m['method'].isin(['linear', 'linear_scaled', 'ruddick2023', 'srf'])]
    return m.groupby(['system_id', 'method'])[['corr_ed', 'corr_model']].median().reset_index()


def main():
    v = verdict(read('vs_prediction'), read('metrics_periods'), read('features_floor'),
                read('vs_prediction_floor'))
    m = pd.read_parquet(METRICS)
    w, s, c = water_vapour(m), scale_only(m), correlations(m)
    v.to_csv(os.path.join(WIGGLES_DIR, 'phase3_g3_numbers.csv'), index=False, float_format='%.4g')
    w.to_csv(os.path.join(WIGGLES_DIR, 'phase3_g3_pwv.csv'), index=False, float_format='%.4g')
    s.to_csv(os.path.join(WIGGLES_DIR, 'phase3_g3_scale.csv'), index=False, float_format='%.4g')
    c.to_csv(os.path.join(WIGGLES_DIR, 'phase3_g3_corr.csv'), index=False, float_format='%.4g')
    pd.set_option('display.width', 220, 'display.max_columns', 60)
    print(v.set_index('system_id').T.to_string())
    j = v[v['judged']]
    print('\nG3 as fixed: %s (%d of %d judged instruments pass)' % (
        'PASS' if j['passed'].all() else 'NOT PASSED', j['passed'].sum(), len(j)))
    for x in (w, s, c):
        print('\n', x.to_string(index=False, float_format=lambda y: '%.3f' % y))


if __name__ == '__main__':
    main()
