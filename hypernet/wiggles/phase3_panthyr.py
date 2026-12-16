"""Phase 3, the PANTHYR control at VEIT (L1A prompts, task 16).

PANTHYR (VEIT_P, Release 2 L2) views the same water with two TriOS RAMSES radiometers: ~10 nm
wide, reported every 2.5 nm, always at 270 deg azimuth.  Its wiggles, if any, have another cause,
so it shows how much rho_w'' structure the water and sky themselves give.

Each VEIT_H sequence is paired with the nearest VEIT_P spectrum of the same day.  Pairs within
60 min are used; the rest of the day's are kept in the table and left out of the medians.

**Both must have the same resolution.**  At h = 1 nm the metric is meaningless on a 2.5 nm grid
(it is 2.5 times that at h = 2.5 nm by construction), and 10 nm smooths most of a line away.  So:

- HYPSTAR's pi Lw and Ed_L are each convolved with a Gaussian that brings the L SRF (2.7 nm) to
  ``WIDTH_P`` = 10 nm, divided, and read on the PANTHYR grid (``smoothed``);
- the metrics of ``wiggle_metrics`` at h = 5 nm (2.5 nm as a secondary) on that grid;
- ``native``: HYPSTAR as measured at h = 5 nm, to show what the smoothing removes.

Per pair and method: rms of rho_w'' near the five solar lines and away, the excess,
corr(rho_w'', Ed''/Ed), and the rms of the difference HYPSTAR - PANTHYR of rho_w'' near the lines
and away.  The floor of that difference is PANTHYR against its own next spectrum within 60 min.
**Two PANTHYR radiometer pairs** served at VEIT (``panthyr``: the serial numbers of the E and L
sensors).  The ratios to ``linear`` are given for each, since they disagree: each pair has fixed
structure of its own.

The release's ``bandwidth`` variable is empty, so ``WIDTH_P`` is the instrument's nominal value;
8 and 12 nm are run as a check.

Outputs: ``hypernet/wiggles/phase3_panthyr.csv`` (medians with bootstrap intervals),
``phase3_panthyr_ratios.csv`` (paired ratios to ``linear``, per radiometer pair),
``phase3_panthyr_pairs.csv`` (per pair), ``figs/phase3/panthyr.png``.  Run from the repository
root: ``python -m hypernet.wiggles.phase3_panthyr``.
"""
import os

import numpy as np
import pandas as pd

from hypernet import whn_explore
from hypernet import wiggle_metrics as wm
from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.phase3_metrics import FIG3
from hypernet.wiggles.phase3_recompute import MANIFEST

METHODS = ('linear', 'linear_scaled', 'ruddick2023', 'srf')
FWHM_L, WIDTH_P, WIDTHS = 2.7, 10.0, (8.0, 10.0, 12.0)
HS = (5.0, 2.5)
MAX_MIN = 60.0


def read_panthyr(path):
    import netCDF4
    with netCDF4.Dataset(path) as d:
        g = {k: np.ma.filled(d.variables[v][:].astype(float), np.nan).ravel() for k, v in (
            ('wave', 'wavelength'), ('rho', 'reflectance_nosc'),
            ('ed', 'downwelling_irradiance_mean'))}
        g['pair'] = '/'.join(str(getattr(d, k)).split('_')[-1] for k in ('e_sensor_sn',
                                                                         'l_sensor_sn'))
    return g


def smooth(wave, y, fwhm, grid):
    """``y`` convolved with a Gaussian of ``fwhm``, read on ``grid`` (NaN near the ends)."""
    s = fwhm / 2.354820045
    d = (np.asarray(grid)[:, None] - wave[None, :]) / s
    k = np.exp(-0.5 * d ** 2) * np.gradient(wave)
    out = k @ y / k.sum(axis=1)
    out[(grid - 2.5 * s < wave[0]) | (grid + 2.5 * s > wave[-1])] = np.nan
    return out


def metrics(wave, rho, ed, h):
    d2 = wm.second_difference(wave, rho, h)
    g = wm.gate_masks(wave)
    a, b, e = wm.rms_in_out(d2, g['solar'], g['away'])
    return d2, dict(rms_solar=a, rms_away=b, excess=e, corr_ed=wm.corr_with_ed(wave, d2, ed, h))


def apart(wave, a, b):
    g = wm.gate_masks(wave)
    return dict(diff_solar=wm.rms((a - b)[g['solar']]), diff_away=wm.rms((a - b)[g['away']]))


def pairs(m, p):
    """Per VEIT_H sequence: nearest VEIT_P file of the same day and the one after it."""
    out = []
    for r in m.to_dict('records'):
        t = pd.to_datetime(r['sequence_time'])
        q = p[p['datetime'].dt.date == t.date()]
        if not len(q):
            continue
        dt = (q['datetime'] - t).dt.total_seconds() / 60
        i = dt.abs().idxmin()
        o = (q['datetime'] - q['datetime'][i]).dt.total_seconds().abs() / 60
        o = o[(o > 0) & (o <= MAX_MIN)]
        out.append(dict(r, path_p=q['path'][i], dt_min=float(dt[i]),
                        path_p2=q['path'][o.idxmin()] if len(o) else None))
    return out


def one(r):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'lw'] + ['ed_' + m for m in METHODS])
    d = d[d['scan'] == -1]
    w, lw = d['wave'].values, np.pi * d['lw'].values.astype(float)
    P = read_panthyr(r['path_p'])
    P2 = read_panthyr(r['path_p2']) if r['path_p2'] else None
    gp = P['wave']
    meta = {k: r[k] for k in ('sequence_time', 'system_id', 'cal_period', 'split', 'sky', 'dt_min')}
    meta['panthyr'] = P['pair']
    rows = []
    for h in HS:
        dp, mp = metrics(gp, P['rho'], P['ed'], h)
        rows.append(dict(meta, h=h, width=WIDTH_P, kind='PANTHYR', method='PANTHYR', **mp))
        if P2 is not None:
            rows[-1].update(apart(gp, metrics(gp, P2['rho'], P2['ed'], h)[0], dp))
        band = (gp >= 400) & (gp <= 700)
        for m in METHODS:
            ed = d['ed_' + m].values.astype(float)
            rows.append(dict(meta, h=h, width=FWHM_L, kind='native', method=m,
                             **metrics(w, lw / ed, ed, h)[1]))
            for wid in WIDTHS:
                f = np.sqrt(wid ** 2 - FWHM_L ** 2)
                e = smooth(w, ed, f, gp)
                rho = smooth(w, lw, f, gp) / e
                dh, mh = metrics(gp, rho, e, h)
                rows.append(dict(meta, h=h, width=wid, kind='smoothed', method=m, **mh,
                                 **apart(gp, dh, dp), level_ratio=float(np.median(
                                     rho[band] / P['rho'][band]))))
    return rows


def summary(df, n_boot=2000, seed=4):
    rng = np.random.default_rng(seed)
    cols = ['rms_solar', 'rms_away', 'excess', 'corr_ed', 'diff_solar', 'diff_away', 'level_ratio']
    rows = []
    q = df[df['dt_min'].abs() <= MAX_MIN]
    for half in ('both', 'test'):
        s = q if half == 'both' else q[q['split'] == 'test']
        for k, g in s.groupby(['system_id', 'h', 'kind', 'width', 'method']):
            r = dict(zip(('system_id', 'h', 'kind', 'width', 'method'), k), split=half, n=len(g))
            for c in cols:
                v = g[c].dropna().values
                r[c] = np.median(v) if v.size else np.nan
                if v.size and c in ('rms_solar', 'excess', 'diff_solar', 'corr_ed'):
                    b = np.median(v[rng.integers(0, v.size, (n_boot, v.size))], axis=1)
                    r[c + '_lo'], r[c + '_hi'] = np.percentile(b, [2.5, 97.5])
            rows.append(r)
    return pd.DataFrame(rows)


def paired(df, n_boot=2000, seed=5):
    """Paired ratios to ``linear`` (smoothed, h = 5 nm): medians with 95 % intervals."""
    rng = np.random.default_rng(seed)
    q = df[(df['dt_min'].abs() <= MAX_MIN) & (df['kind'] == 'smoothed')]
    rows = []
    for (i, pp, h, wid), g in q.groupby(['system_id', 'panthyr', 'h', 'width']):
        t = g.set_index(['sequence_time', 'method'])[['rms_solar', 'rms_away', 'diff_solar',
                                                      'diff_away']].unstack()
        for m in METHODS[1:]:
            r = dict(system_id=i, panthyr=pp, h=h, width=wid, method=m, n=len(t))
            for c in ('rms_solar', 'rms_away', 'diff_solar', 'diff_away'):
                v = (t[c][m] / t[c]['linear']).values
                b = np.median(v[rng.integers(0, v.size, (n_boot, v.size))], axis=1)
                r.update({c: np.median(v), c + '_lo': np.percentile(b, 2.5),
                          c + '_hi': np.percentile(b, 97.5), c + '_frac': float((v < 1).mean())})
            rows.append(r)
    return pd.DataFrame(rows)


def figure(df, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cols = {'linear': '#8a8a8a', 'linear_scaled': '#eda100', 'ruddick2023': '#2a78d6',
            'srf': '#1baf7a', 'PANTHYR': '#7a5cc7'}
    q = df[(df['h'] == 5.0) & (df['dt_min'].abs() <= MAX_MIN) & (df['width'] == WIDTH_P)]
    fig, axs = plt.subplots(1, 3, figsize=(16, 5))
    inst = ['HYPSTAR_122304', 'HYPSTAR_122305']
    for ax, (c, lab, t) in zip(axs[[0, 2]], (
            ('rms_solar', "rms ρw'' near the solar lines (10⁻⁵ nm⁻²)", '(a) near the lines'),
            ('corr_ed', "corr(ρw'', Ed''/Ed), 400–700 nm",
             '(c) correlation with its own Ed\n(PANTHYR: ○ 8697/8699, △ 8533/8534)'))):
        f = 1.0 if c == 'corr_ed' else 1e5
        for i, s in enumerate(inst):
            for k, (m, col) in enumerate(cols.items()):
                g = q[(q['system_id'] == s) & (q['method'] == m)]
                x = i + (k - 2) * 0.17
                for pp, mk in (('8697/8699', 'o'), ('8533/8534', '^')):
                    v = f * g[g['panthyr'] == pp][c].values
                    ax.plot(x + np.random.default_rng(k).uniform(-.04, .04, v.size), v, ls='',
                            marker=mk if m == 'PANTHYR' else 'o', ms=4, alpha=0.5, color=col)
                ax.plot([x - .07, x + .07], [f * g[c].median()] * 2, color=col, lw=3,
                        label=m if i == 0 else None)
        if f > 1:
            ax.set_yscale('log')
        else:
            ax.axhline(0, color='#444', lw=0.8)
        n = [q[(q['system_id'] == s) & (q['method'] == 'srf')].shape[0] for s in inst]
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['122304 (narrow-E), %d pairs' % n[0], '122305 (E ≈ L), %d pairs' % n[1]])
        ax.set_ylabel(lab)
        ax.set_title(t, fontsize=10, loc='left')
    ax = axs[1]
    t = q[q['kind'] == 'smoothed'].set_index(['system_id', 'panthyr', 'sequence_time', 'method'])[
        'diff_solar'].unstack()
    names = []
    for i, (k, g) in enumerate(t.groupby(level=[0, 1])):
        names.append('%s vs\n%s (%d)' % (k[0][-6:], k[1], len(g)))
        for j, m in enumerate(METHODS[1:]):
            v = (g[m] / g['linear']).values
            x = i + (j - 1) * 0.24
            ax.plot(x + np.random.default_rng(j).uniform(-.06, .06, v.size), v, ls='', marker='o',
                    ms=4, alpha=0.5, color=cols[m])
            ax.plot([x - .1, x + .1], [np.median(v)] * 2, color=cols[m], lw=3)
    ax.axhline(1, color='#444', lw=0.8)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names)
    ax.set_ylabel("rms of ρw'' HYPSTAR − PANTHYR, relative to linear")
    ax.set_title('(b) distance to PANTHYR near the lines, per PANTHYR radiometer pair',
                 fontsize=10, loc='left')
    for ax in axs:
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    h_, l_ = axs[0].get_legend_handles_labels()
    fig.legend(h_, l_, fontsize=9, frameon=False, ncol=5, loc='lower center')
    fig.suptitle('VEIT: HYPSTAR smoothed to 10 nm on the PANTHYR grid, h = 5 nm, pairs within '
                 '60 min (both halves)', fontsize=10.5, x=0.05, ha='left')
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    m = pd.read_parquet(MANIFEST)
    m = m[m['reproduced'] & (m['site_code'] == 'VEIT')]
    ix = whn_explore.build_index(save=False)
    p = ix[ix['site'] == 'VEIT_P'].reset_index(drop=True)
    pr = pairs(m, p)
    df = pd.DataFrame([r for x in pr for r in one(x)])
    df.to_csv(os.path.join(WIGGLES_DIR, 'phase3_panthyr_pairs.csv'), index=False,
              float_format='%.4g')
    s, t = summary(df), paired(df)
    s.to_csv(os.path.join(WIGGLES_DIR, 'phase3_panthyr.csv'), index=False, float_format='%.4g')
    t.to_csv(os.path.join(WIGGLES_DIR, 'phase3_panthyr_ratios.csv'), index=False,
             float_format='%.4g')
    figure(df, os.path.join(FIG3, 'panthyr.png'))
    pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.max_rows', 200)
    f3 = (lambda x: '%.3g' % x)
    u = pd.DataFrame(pr)
    print('%d of %d sequences have a PANTHYR spectrum that day; within %g min: %d (%s)' % (
        len(u), len(m), MAX_MIN, (u['dt_min'].abs() <= MAX_MIN).sum(),
        u[u['dt_min'].abs() <= MAX_MIN].groupby(['system_id', 'split']).size().to_dict()))
    print(s[(s['width'].isin([FWHM_L, WIDTH_P]))].to_string(index=False, float_format=f3))
    print(t.to_string(index=False, float_format=f3))
    q = df[(df['dt_min'].abs() <= MAX_MIN) & (df['h'] == 5.0) & (df['width'] == WIDTH_P)]
    print(q[q['method'] == 'PANTHYR'].groupby('panthyr')[['corr_ed', 'rms_solar']].agg(
        ['size', 'median', 'min', 'max']).to_string(float_format=f3))
    return df


if __name__ == '__main__':
    main()
