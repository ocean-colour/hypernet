"""Phase 3, feature preservation (L1A prompts, task 14): does the correction leave what is real?

An Ed interpolation multiplies rho_w by Ed(linear) / Ed(method), which knows nothing of the
water.  It can therefore change a real feature only through the structure of that ratio.  Three
checks, for the L2A average of every sequence (``nosc``) and each method against ``linear``:

1. **The fluorescence peak.**  ``height``: mean rho_w over 677-683 nm (before O2-B) above the
   straight line between 660-668 and 703-712 nm.  And the rms of rho_w'' over 670-700 nm, split
   at 684 nm into the side without a line and O2-B, at h = 1 and 5 nm.
2. **The pure-water shoulders** above 600 nm: ln[rho(blue side) / rho(red side)] of the steps
   in water absorption near 600, 660, 740 and 830 nm, in windows of 5-9 nm.
3. **The smoothness floor**: rms of rho_w'' away from the lines, within the limits of
   ``phase3_prediction_gate.csv`` (Setup #0b, question 1), not the ``linear`` value.

A feature counts as unchanged if the median |change| is below 1 % (of the height, or of the
blue / red ratio) and below the standard error over the water scans of the same sequence.  This
rule was written before the script was run.

The twin of ``phase1_prediction`` gets the same measurement (``realistic``), with its truth.

Outputs: ``hypernet/wiggles/phase3_features.csv`` (per instrument, site and split),
``phase3_features_twin.csv``, ``phase3_features_floor.csv``, ``figs/phase3/features.png``; per
sequence ``$OS_COLOR/hypernet/wiggles/phase3/features.parquet``.  Run from the repository
root: ``python -m hypernet.wiggles.phase3_features [--workers 12]``.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import twin  # noqa: E402
from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.wiggles import WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase1_prediction import retrievals  # noqa: E402
from hypernet.wiggles.phase1_twin import HS, L_RANGE  # noqa: E402
from hypernet.wiggles.phase3_metrics import FIG3, KEEP, METRICS, NARROW_E  # noqa: E402
from hypernet.wiggles.phase3_prediction import AWAY_TOL, GATE  # noqa: E402
from hypernet.wiggles.phase3_recompute import MANIFEST, PHASE3  # noqa: E402

FEATURES = os.path.join(PHASE3, 'features.parquet')
METHODS = ('linear', 'linear_scaled', 'ruddick2023', 'srf', 'product')
PEAK, BASE = (677.0, 683.0), ((660.0, 668.0), (703.0, 712.0))
PEAK_SITES = ('VEIT', 'GAIT', 'MAFR')
#: shoulder: (blue side, red side)
SHOULDERS = {'600': ((576.0, 582.0), (606.0, 614.0)), '660': ((640.0, 648.0), (664.0, 670.0)),
             '740': ((710.0, 716.0), (746.0, 752.0)), '830': ((805.0, 811.0), (846.0, 852.0))}
SIDES = {'peak': (670.0, 700.0), 'peak_free': (670.0, 684.0), 'peak_O2B': (684.0, 700.0),
         'seam': (682.0, 686.0)}          # where ``product`` switches to linear
TOL = 0.01


def mean_in(wave, y, r):
    return float(np.mean(y[(wave >= r[0]) & (wave <= r[1])]))


def height(wave, rho):
    """The peak above the straight line between the two base windows."""
    a, b = BASE
    x, xa, xb = (mean_in(wave, wave, r) for r in (PEAK, a, b))     # of the pixels used
    ya, yb = mean_in(wave, rho, a), mean_in(wave, rho, b)
    return mean_in(wave, rho, PEAK) - (ya + (yb - ya) * (x - xa) / (xb - xa))


def shoulder(wave, rho, name):
    """ln(blue / red), NaN where a side is not positive."""
    a, b = (mean_in(wave, rho, r) for r in SHOULDERS[name])
    return float(np.log(a / b)) if a > 0 and b > 0 else np.nan


def features(wave, rho):
    out = {'height': height(wave, rho)}
    out.update({'s' + n: shoulder(wave, rho, n) for n in SHOULDERS})
    for h in HS:
        d2 = wm.second_difference(wave, rho, h)
        out.update({'d2_%s_h%g' % (n, h): wm.rms(d2[wm.region_mask(wave, [r])])
                    for n, r in SIDES.items()})
    return out


BROAD = ['height'] + ['s' + n for n in SHOULDERS]


def one(r):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave'] + ['nosc_' + m for m in METHODS])
    d = d[d['wave'].between(*L_RANGE)]
    s = {k: g for k, g in d.groupby('scan')}
    w = s[-1]['wave'].values
    scans = pd.DataFrame([features(w, s[k]['nosc_linear'].values.astype(float))
                          for k in s if k >= 0])
    se = {'se_' + c: float(scans[c].std(ddof=1) / np.sqrt(scans[c].notna().sum())) for c in BROAD}
    f = {m: features(w, s[-1]['nosc_' + m].values.astype(float)) for m in METHODS}
    rows = []
    for m in METHODS:
        rows.append(dict({k: r[k] for k in KEEP}, method=m, **f[m], **se,
                         **{'d_' + c: f[m][c] - f['linear'][c] for c in BROAD},
                         **{'r_' + c: f[m][c] / f['linear'][c] for c in f[m]
                            if c.startswith('d2_')}))
    return rows


def twin_scene(args):
    meta, w, truth, _, gen = retrievals(*args)
    t, rows = features(w, truth), []
    for sc, d, rho in gen:
        if sc != 'realistic' or d not in (0.0, 0.4, 0.5):
            continue
        f = {m: features(w, rho[m]) for m in rho}
        for m in rho:
            rows.append(dict(scene=meta['scene'], dfwhm=d, method=m, height_true=t['height'],
                             **{'d_' + c: f[m][c] - f['linear'][c] for c in BROAD},
                             **{'err_' + c: f[m][c] - t[c] for c in BROAD},
                             **{'r_' + c: f[m][c] / f['linear'][c] for c in t
                                if c.startswith('d2_')}))
    return rows


def summary(df):
    """Per instrument, site, split and method: median |change| in %, against the scans."""
    rows = []
    for k, g in df.groupby(['system_id', 'site_code', 'split', 'method']):
        r = dict(zip(('system_id', 'site_code', 'split', 'method'), k), n=len(g))
        h0 = (g['height'] - g['d_height'])
        r.update(height_linear=h0.median(), height_se=g['se_height'].median(),
                 frac_peak=float((h0 > 2 * g['se_height']).mean()),
                 height_change=100 * g['d_height'].median() / abs(h0.median()),
                 height_abs_change=100 * (g['d_height'].abs() / h0.abs()).median(),
                 height_over_se=(g['d_height'].abs() / g['se_height']).median())
        for s in SHOULDERS:
            c = g['d_s' + s]
            r.update({'s%s_n' % s: int(c.notna().sum()), 's%s_change' % s: 100 * c.median(),
                      's%s_abs_change' % s: 100 * c.abs().median(),
                      's%s_over_se' % s: (c.abs() / g['se_s' + s]).median()})
        r.update(g[[c for c in g if c.startswith('r_')]].median())
        for c in ['height'] + ['s' + n for n in SHOULDERS]:
            r['ok_' + c] = bool(r[c + '_abs_change'] < 100 * TOL and r[c + '_over_se'] < 1)
        rows.append(r)
    return pd.DataFrame(rows)


def floor():
    """The away-from-lines level of the product's method against its limits."""
    m = pd.read_parquet(METRICS)
    m = m[m['h'] == 1.0]
    gate = pd.read_csv(GATE)
    rows = []
    for (i, split), g in m.groupby(['system_id', 'split']):
        t = gate[gate['system_id'] == i].set_index('cal_period')
        meth = 'srf' if t['method'].iloc[0] == 'srf' else 'linear_scaled'
        q = g[g['method'] == meth]
        ratio = 1 - q['red_rms_away']
        lo = q['cal_period'].map(t['min_away'])
        rows.append(dict(system_id=i, split=split, method=meth, n=len(q),
                         away_ratio=ratio.median(), predicted=float((lo + AWAY_TOL).mean()),
                         min_away=lo.mean(), max_away=1 + AWAY_TOL,
                         n_below=int((ratio < lo).sum()), n_above=int((ratio > 1 + AWAY_TOL).sum()),
                         ok=bool(lo.mean() <= ratio.median() <= 1 + AWAY_TOL)))
    return pd.DataFrame(rows)


def figure(df, fl, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cols = {'linear_scaled': '#eda100', 'ruddick2023': '#2a78d6', 'srf': '#1baf7a'}
    fig, axs = plt.subplots(1, 3, figsize=(18, 5.4))
    ax = axs[0]
    p = df[df['site_code'].isin(PEAK_SITES)]
    order = [i for i in NARROW_E if i in set(p['system_id'])] + sorted(
        set(p['system_id']) - set(NARROW_E))
    for k, (m, c) in enumerate(cols.items()):
        for i, s in enumerate(order):
            g = p[(p['system_id'] == s) & (p['method'] == m)]
            v = (g['d_height'] / g['se_height']).values
            x = i + (k - 1) * 0.24
            ax.plot(x + np.random.default_rng(i).uniform(-.07, .07, v.size), v, ls='', marker='o',
                    ms=3, alpha=0.45, color=c)
            ax.plot([x - .1, x + .1], [np.median(v)] * 2, color=c, lw=3,
                    label=m if i == 0 else None)
    ax.axhspan(-1, 1, color='#999', alpha=0.15, lw=0)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(['%s\n%s' % (s[-6:], p[p['system_id'] == s]['site_code'].iloc[0])
                        for s in order])
    ax.set_ylabel('change of the 683 nm height / scan standard error')
    ax.set_title('(a) fluorescence peak (grey: within the scan error)', fontsize=10, loc='left')
    ax.legend(fontsize=8, frameon=False)
    ax = axs[1]
    for k, (m, c) in enumerate(cols.items()):
        for nar, mk, off in ((True, 'o', -0.05), (False, 's', 0.05)):
            g = df[(df['method'] == m) & (df['system_id'].isin(NARROW_E) == nar)]
            for j, s in enumerate(SHOULDERS):
                q = 100 * g['d_s' + s].dropna().quantile([0.05, 0.5, 0.95]).values
                x = j + (k - 1) * 0.24 + off
                ax.plot([x, x], q[[0, 2]], color=c, lw=1.5)
                ax.plot(x, q[1], ls='', marker=mk, ms=6, color=c,
                        label='%s, %s' % (m, 'narrow-E' if nar else 'E ≈ L') if j == 0 else None)
    ax.axhline(0, color='#444', lw=0.8)
    for y in (-1, 1):
        ax.axhline(y, color='#888', lw=0.8, ls='--')
    ax.set_xticks(range(len(SHOULDERS)))
    ax.set_xticklabels(['%s nm' % s for s in SHOULDERS])
    ax.set_ylabel('change of blue / red ratio (%)')
    ax.set_ylim(-1.4, 1.4)
    ax.set_title('(b) water shoulders (median, 5–95 %; dashed: 1 %)', fontsize=10, loc='left')
    ax.legend(fontsize=7.5, frameon=False, ncol=3, loc='lower left')
    ax = axs[2]
    q = fl[fl['split'] == 'test'].reset_index(drop=True)
    for i, r in q.iterrows():
        ax.plot([i, i], [r['min_away'], r['max_away']], color='#bbb', lw=9, solid_capstyle='butt',
                label='allowed' if i == 0 else None)
        ax.plot([i - .18, i + .18], [r['predicted']] * 2, color='#444', lw=1.5,
                label='predicted' if i == 0 else None)
        ax.plot(i, r['away_ratio'], ls='', marker='o', ms=8,
                color=cols[r['method']])
    ax.set_xticks(range(len(q)))
    ax.set_xticklabels(['%s\n%s' % (r['system_id'][-6:], r['method'].replace('_', '\n'))
                        for _, r in q.iterrows()], fontsize=8)
    ax.set_ylabel("rms ρw'' away from the lines / linear")
    ax.set_title('(c) smoothness floor, test half', fontsize=10, loc='left')
    ax.legend(fontsize=8, frameon=False, loc='lower right')
    for ax in axs:
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description='does the correction leave real features alone?')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    m = pd.read_parquet(MANIFEST)
    m = m[m['reproduced']]
    with get_context('spawn').Pool(a.workers) as pool:
        df = pd.DataFrame([r for x in pool.map(one, m.to_dict('records')) for r in x])
        n = len(twin.load_fields()['name'])
        tw = pd.DataFrame([r for x in pool.map(twin_scene, [(i, i) for i in range(n)]) for r in x])
    df.to_parquet(FEATURES, index=False)
    s, fl = summary(df), floor()
    t = tw.drop(columns='scene').groupby(['dfwhm', 'method']).median().reset_index()
    for x, n in ((s, ''), (t, '_twin'), (fl, '_floor')):
        x.to_csv(os.path.join(WIGGLES_DIR, 'phase3_features%s.csv' % n), index=False,
                 float_format='%.4g')
    os.makedirs(FIG3, exist_ok=True)
    figure(df, fl, os.path.join(FIG3, 'features.png'))
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    q = s[s['method'] != 'linear']
    k = ['system_id', 'site_code', 'split', 'method', 'n']
    f3 = (lambda x: '%.3g' % x)
    print(q[k + [c for c in s if c.startswith('height')] + ['frac_peak', 'ok_height']].to_string(
        index=False, float_format=f3))
    print(q[k + [c for c in s if c.startswith('r_')]].to_string(index=False, float_format=f3))
    print(q[k + [c for c in s if c.startswith('s') and '_' in c and c not in k] +
            [c for c in s if c.startswith('ok_s')]].to_string(index=False, float_format=f3))
    print('\ntwin:\n', t.to_string(index=False, float_format=f3))
    print('\n', fl.to_string(index=False, float_format=f3))
    return df


if __name__ == '__main__':
    main()
