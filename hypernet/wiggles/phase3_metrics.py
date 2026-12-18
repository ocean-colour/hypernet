"""Phase 3, the wiggle metrics per sequence and method (L1A prompts, task 13).

Reads the recomputed rho_w of ``phase3_recompute`` (the L2A average; ``nosc``, whose rho_w''
equals that of ``reflectance``), cut to the twin's L range, and gives per sequence and method,
at h = 1 nm (``h`` = 5 nm as a secondary):

- ``excess_solar``: sqrt(rms_line^2 - rms_away^2) of rho_w'' for the five solar lines, the
  quantity gate G3 scores; ``excess_cahk`` for Ca H/K.  Pixels: ``wiggle_metrics.gate_masks``,
  as for the prediction (``phase3_prediction``);
- ``rms_away``, and the rms and excess of each of the ten lines (+-5 nm);
- ``corr_ed``: corr(rho_w'', Ed''/Ed) over 400-700 nm, Ed being the method's own;
- ``corr_model``: the same against the model irradiance through the L SRF at the corrected L
  wavelengths.  It is one noise-free regressor for all methods, so it does not share Ed's
  noise with rho_w;
- ``rms_<window>``: O2-A, O2-B and the three water regions, reported and not scored.

``red_<x>`` = 1 - x / x(linear), per sequence.  It is undefined where ``linear`` has no excess.
``product`` carries the steps of Q&A Task 12, question 3, outside the scored pixels.

Outputs: ``$OS_COLOR/hypernet/wiggles/phase3/metrics.parquet`` (sequence x method x h); the
committed ``hypernet/wiggles/phase3_metrics.csv`` (medians by instrument, water type, sky class
and split), ``phase3_metrics_periods.csv`` (bootstrap intervals, per calibration period),
``phase3_metrics_sky.csv`` (does the gain depend on the sky?) and ``figs/phase3/metrics.png``.  Gate G3 itself is task 18.  Run from the repository root::

    python -m hypernet.wiggles.phase3_metrics [--workers 12] [--summary]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import edinterp, emod, srftable  # noqa: E402
from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.srfcal import HALF, LAM0  # noqa: E402
from hypernet.wiggles import FIGDIR, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase1_twin import HS, L_RANGE  # noqa: E402
from hypernet.wiggles.phase3_recompute import MANIFEST, METHODS, PHASE3, TABLE_CAL  # noqa: E402

METRICS = os.path.join(PHASE3, 'metrics.parquet')
FIG3 = FIGDIR.replace('phase0', 'phase3')
WINDOWS = {'O2A': wm.O2_REGIONS[0], 'O2B': wm.O2_REGIONS[1], 'W720': (700.0, 745.0),
           'W820': (785.0, 845.0), 'W936': (890.0, L_RANGE[1])}
NARROW_E = ('HYPSTAR_120242', 'HYPSTAR_122302', 'HYPSTAR_122304')
KEEP = ['row', 'site_code', 'sequence_time', 'system_id', 'cal_period', 'split', 'sky',
        'water_type', 'ld_ed_750', 'sza_l1a', 'month', 'table_method', 'reproduced']
KEY = ['site_code', 'sequence_time', 'h']
REDUCED = ('excess_solar', 'excess_cahk', 'rms_away')


def key(name):
    return name.replace(' ', '_')


def metrics(wave, rho, ed, model, h, half=wm.HALF):
    """The metrics of one spectrum: dict.  ``model``: the model irradiance on ``wave``.

    ``h``: the step of the second difference, nm; ``half``: the half-width of the line
    windows, nm (gate G3: 1 and 5).  Both are lengths in wavelength, not pixels.
    """
    d2 = wm.second_difference(wave, rho, h)
    g = wm.gate_masks(wave, half)
    out = {'rms_away': wm.rms(d2[g['away']])}
    for n in ('solar', 'cahk'):
        out['rms_' + n], _, out['excess_' + n] = wm.rms_in_out(d2, g[n], g['away'])
    for n in wm.LINES10:
        out['rms_' + key(n)], _, out['excess_' + key(n)] = wm.rms_in_out(
            d2, wm.line_mask(wave, [n], half), g['away'])
    for n, r in WINDOWS.items():
        out['rms_' + n] = wm.rms(d2[wm.region_mask(wave, [r])])
    out['corr_ed'] = wm.corr_with_ed(wave, d2, ed, h)
    out['corr_model'] = wm.corr_with_ed(wave, d2, model, h)
    return out


def one(r):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave'] + [
        k + '_' + m for m in METHODS for k in ('ed', 'nosc')])
    d = d[(d['scan'] == -1) & d['wave'].between(*L_RANGE)]
    w = d['wave'].values
    table = srftable.load_srf_table(r.get('srf_table', TABLE_CAL))
    em = emod.emod_for(r['sza_l1a'])
    lam = w + r['shift_Ld'] + r['stretch_Ld'] * (w - LAM0) / HALF
    mod = edinterp.model_on_grid(em, lam, srftable.srf_for(r['system_id'], 'Ld',
                                                           r['sequence_time'], table))
    band = (w >= wm.CORR_BAND[0]) & (w <= wm.CORR_BAND[1])
    rows = []
    for m in METHODS:
        rho, ed = (d[k + '_' + m].values.astype(float) for k in ('nosc', 'ed'))
        for h in HS:
            rows.append(dict({k: r[k] for k in KEEP}, method=m, h=h,
                             rho_level=float(np.median(rho[band])),
                             **metrics(w, rho, ed, mod, h)))
    return rows


def all_sequences(manifest, workers=12):
    """The metrics of every reproduced sequence of a ``phase3_recompute`` manifest."""
    m = pd.read_parquet(manifest)
    m = m[m['reproduced']]
    with get_context('spawn').Pool(workers) as pool:
        df = pd.DataFrame([r for x in pool.map(one, m.to_dict('records')) for r in x])
    return reductions(df)


def reductions(df):
    """Add ``red_<x>`` = 1 - x / x(linear); NaN where linear has none."""
    lin = df[df['method'] == 'linear'].set_index(KEY)[list(REDUCED)]
    j = df[KEY].join(lin, on=KEY)
    for c in REDUCED:
        df['red_' + c] = 1.0 - df[c].values / j[c].where(j[c] > 0).values
    return df


def summary(df):
    """Medians by group, for each ``split`` and for sky class 'all' and each class."""
    num = [c for c in df.columns if c.startswith(('rms_', 'excess_', 'corr_', 'red_'))]
    rows = []
    for sky in ('all', None):
        by = ['system_id', 'water_type', 'split', 'method', 'h'] + (['sky'] if sky is None else [])
        for k, g in df.groupby(by, observed=True):
            r = dict(zip(by, k))
            r['sky'] = r.get('sky', sky)
            r.update(n=len(g), n_defined=int(g['red_excess_solar'].notna().sum()),
                     frac_improved=float((g['red_excess_solar'].dropna() > 0).mean())
                     if g['red_excess_solar'].notna().any() else np.nan)
            r.update(g[num].median())
            r.update(red_solar_q25=g['red_excess_solar'].quantile(0.25),
                     red_solar_q75=g['red_excess_solar'].quantile(0.75))
            rows.append(r)
    s = pd.DataFrame(rows)
    head = ['system_id', 'water_type', 'sky', 'split', 'h', 'method', 'n', 'n_defined',
            'frac_improved', 'red_excess_solar', 'red_solar_q25', 'red_solar_q75']
    return s[head + [c for c in s.columns if c not in head]].sort_values(
        ['h', 'system_id', 'water_type', 'sky', 'split', 'method'], ignore_index=True)


def sky_dependence(df, n_boot=2000, seed=1):
    """For ``srf`` on the narrow-E instruments: the gain in clear against not-clear sky, and
    its rank correlation with Ld/Ed at 750 nm."""
    from scipy.stats import mannwhitneyu, spearmanr
    rng = np.random.default_rng(seed)
    q = df[(df['method'] == 'srf') & (df['h'] == 1.0) & df['system_id'].isin(NARROW_E)]
    rows = []
    for c in ('red_excess_solar', 'red_excess_cahk', 'red_rms_away'):
        for (i, w), g in [(('all', 'all'), q)] + list(q.groupby(['system_id', 'water_type'])):
            g = g[g[c].notna()]
            a, b = g[g['sky'] == 'clear'][c].values, g[g['sky'] != 'clear'][c].values
            d = [np.median(rng.choice(b, b.size)) - np.median(rng.choice(a, a.size))
                 for _ in range(n_boot)]
            rho, p = spearmanr(g['ld_ed_750'], g[c])
            rows.append(dict(quantity=c, system_id=i, water_type=w, n_clear=a.size,
                             n_other=b.size, clear=np.median(a), other=np.median(b),
                             diff=np.median(b) - np.median(a), diff_lo=np.percentile(d, 2.5),
                             diff_hi=np.percentile(d, 97.5), p_mw=mannwhitneyu(a, b).pvalue,
                             spearman_ld_ed_750=rho, p_spearman=p))
    return pd.DataFrame(rows)


def by_period(df, n_boot=2000, seed=2):
    """Per instrument (and per calibration period) and split, for the method that ships where
    the table says so and for ``srf``: the changes from ``linear`` with 95 % bootstrap
    intervals over sequences.

    ``excess_ratio`` is the ratio of the median excesses (a sequence without one counts as 0);
    ``rms_ratio`` that of the line-region rms itself, which stays defined when the excess is
    close to nothing.
    """
    rng = np.random.default_rng(seed)
    w = df[df['h'] == 1.0].set_index(['system_id', 'cal_period', 'split', 'site_code',
                                      'sequence_time', 'method'])
    w = w[['excess_solar', 'rms_solar', 'rms_away']].unstack('method')
    rows = []
    for (i, split), g0 in w.groupby(level=['system_id', 'split']):
        per = list(g0.groupby(level='cal_period'))
        for period, g in [('all', g0)] + (per if len(per) > 1 else []):
            for m in ('linear_scaled', 'ruddick2023', 'srf'):
                e0, e1 = (g[('excess_solar', x)].values for x in ('linear', m))
                a0, a1 = (g[('rms_away', x)].values for x in ('linear', m))
                r0, r1 = (g[('rms_solar', x)].values for x in ('linear', m))
                ok = e0 > 0
                f = {'reduction': lambda k: np.median(1 - e1[k][ok[k]] / e0[k][ok[k]]),
                     'excess_ratio': lambda k: np.median(e1[k]) / np.median(e0[k]),
                     'rms_ratio': lambda k: np.median(r1[k] / r0[k]),
                     'away_ratio': lambda k: np.median(a1[k] / a0[k])}
                r = dict(system_id=i, cal_period=period, split=split, method=m, n=len(g),
                         n_defined=int(ok.sum()), line_over_away=float(np.median(r0 / a0)))
                draws = [rng.integers(0, len(g), len(g)) for _ in range(n_boot)]
                for c, fn in f.items():
                    with np.errstate(all='ignore'):
                        b = np.array([fn(k) for k in draws if ok[k].any()])
                        r[c] = float(fn(np.arange(len(g))))
                    b = b[np.isfinite(b)]
                    r[c + '_lo'], r[c + '_hi'] = np.percentile(b, [2.5, 97.5])
                rows.append(r)
    return pd.DataFrame(rows)


def figure(df, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    q = df[df['h'] == 1.0]
    order = [i for i in NARROW_E] + sorted(set(q['system_id']) - set(NARROW_E))
    cols = {'linear': '#8a8a8a', 'linear_scaled': '#eda100', 'ruddick2023': '#2a78d6',
            'srf': '#1baf7a'}
    fig, axs = plt.subplots(2, 3, figsize=(18, 9))
    for ax, (c, lab) in zip(axs.flat[[0, 1, 2]], (
            ('red_excess_solar', 'reduction of the excess,\nfive solar lines (%)'),
            ('red_rms_away', "reduction of rms ρw''\naway from the lines (%)"),
            ('corr_ed', "corr(ρw'', Ed''/Ed), 400–700 nm"))):
        ms = [m for m in cols if c == 'corr_ed' or m != 'linear']
        f = 1.0 if c == 'corr_ed' else 100.0
        for k, m in enumerate(ms):
            for i, s in enumerate(order):
                v = f * q[(q['method'] == m) & (q['system_id'] == s)][c].dropna().values
                x = i + (k - (len(ms) - 1) / 2) * 0.21
                ax.plot(x + np.random.default_rng(i).uniform(-.06, .06, v.size),
                        np.clip(v, -100, 100) if f > 1 else v, ls='', marker='o', ms=2.6,
                        alpha=0.45, color=cols[m])
                ax.plot([x - .09, x + .09], [np.median(v)] * 2, color=cols[m], lw=3,
                        label=m if i == 0 else None)
        ax.axhline(0, color='#444', lw=0.8)
        ax.axvline(2.5, color='#bbb', lw=0.8, ls='--')
        ax.set_xticks(range(len(order)))
        ax.set_xticklabels([s[-6:] for s in order])
        ax.set_ylabel(lab)
        if c == 'red_excess_solar':
            ax.set_ylim(-125, 105)
        else:
            ax.set_ylim(*((-9, None) if c == 'red_rms_away' else (-0.82, None)))
        ax.legend(fontsize=8, frameon=False, loc='lower left', ncol=2)
    axs[0, 0].set_title('(a) near the lines (points clipped at ±100 %)', fontsize=10, loc='left')
    axs[0, 1].set_title('(b) away from the lines', fontsize=10, loc='left')
    axs[0, 2].set_title('(c) correlation with the irradiance structure', fontsize=10, loc='left')
    s = q[(q['method'] == 'srf') & q['system_id'].isin(NARROW_E)]
    for ax, c, lab, t in (
            (axs[1, 0], 'red_excess_solar', 'reduction of the excess with srf (%)',
             '(d) the gain near the lines against sky brightness'),
            (axs[1, 1], 'red_rms_away', "reduction of rms ρw'' away from the lines, srf (%)",
             '(e) away from the lines against sky brightness')):
        for i, mk in zip(NARROW_E, 'svo'):
            for sky, col in (('clear', '#2a78d6'), ('not clear', '#eb6834')):
                g = s[(s['system_id'] == i) & ((s['sky'] == 'clear') == (sky == 'clear'))]
                ax.plot(g['ld_ed_750'], 100 * g[c], ls='', marker=mk, ms=5, alpha=0.7,
                        color=col, label='%s, %s' % (i[-6:], sky))
        ax.set_xscale('log')
        ax.set_ylim((25 if c == 'red_excess_solar' else -5), None)
        ax.set_xlabel('Ld/Ed at 750 nm (sr⁻¹)')
        ax.set_ylabel(lab)
        ax.set_title(t + ', narrow-E', fontsize=10, loc='left')
        ax.legend(fontsize=8, frameon=False, ncol=3)
    ax = axs[1, 2]
    names = [n for n in wm.LINES10 if n in wm.SOLAR5 + wm.CA_HK]
    for m in cols:
        for narrow, ls, mk in ((True, '-', 'o'), (False, ':', 's')):
            g = q[(q['method'] == m) & (q['system_id'].isin(NARROW_E) == narrow)]
            y = [np.median(g['rms_' + key(n)] / g['rms_away']) for n in names]
            ax.plot(range(len(names)), y, ls=ls, marker=mk, ms=5, color=cols[m],
                    label='%s, %s' % (m, 'narrow-E' if narrow else 'E ≈ L'))
    ax.axhline(1, color='#444', lw=0.8)
    ax.set_yscale('log')
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(names)
    ax.set_ylabel("rms ρw'' at the line / away")
    ax.set_title('(f) by line (medians)', fontsize=10, loc='left')
    ax.legend(fontsize=8, frameon=False, ncol=2)
    for ax in axs.flat:
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    fig.suptitle("ρw'' at h = 1 nm, all %d sequences (both halves); bars are medians; narrow-E "
                 'instruments left of the dashed line' % (len(q) // len(METHODS)), fontsize=10.5,
                 x=0.06, ha='left')
    fig.tight_layout()
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description='the wiggle metrics, per sequence and method')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--summary', action='store_true', help='from the existing metrics')
    a = ap.parse_args(argv)
    if a.summary:
        df = pd.read_parquet(METRICS)
    else:
        df = all_sequences(MANIFEST, a.workers)
        df.to_parquet(METRICS, index=False)
    s = summary(df)
    s.to_csv(os.path.join(WIGGLES_DIR, 'phase3_metrics.csv'), index=False, float_format='%.4g')
    k = sky_dependence(df)
    k.to_csv(os.path.join(WIGGLES_DIR, 'phase3_metrics_sky.csv'), index=False,
             float_format='%.4g')
    b = by_period(df)
    b.to_csv(os.path.join(WIGGLES_DIR, 'phase3_metrics_periods.csv'), index=False,
             float_format='%.4g')
    figure(df, os.path.join(FIG3, 'metrics.png'))
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    q = s[(s['h'] == 1.0) & (s['sky'] == 'all')]
    for c in ('red_excess_solar', 'frac_improved', 'red_excess_cahk', 'red_rms_away', 'corr_ed',
              'corr_model', 'excess_solar', 'n_defined'):
        print('\n%s (h = 1 nm)' % c)
        print(q.pivot_table(index=['system_id', 'water_type', 'split'], columns='method',
                            values=c)[list(METHODS)].to_string(
                                float_format=(lambda x: '%.3g' % x)))
    print('\nthe windows that are not scored: median rms / rms of linear (h = 1 nm)')
    z = df[(df['h'] == 1.0)].set_index(['site_code', 'sequence_time'])
    lin = z[z['method'] == 'linear']
    for m in ('ruddick2023', 'srf', 'srf_pwv', 'product'):
        x = z[z['method'] == m]
        for nar in (True, False):
            t = x['system_id'].isin(NARROW_E) == nar
            print('  %-12s %-8s' % (m, 'narrow-E' if nar else 'E ~ L'), '  '.join(
                '%s %.2f' % (n, (x[t]['rms_' + n] / lin.loc[x[t].index, 'rms_' + n]).median())
                for n in list(WINDOWS) + ['H_alpha']))
    print('\n', b.to_string(index=False, float_format=lambda x: '%.3g' % x))
    print('\n', k.to_string(index=False, float_format=lambda x: '%.3g' % x))
    return df


if __name__ == '__main__':
    main()
