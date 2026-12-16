"""Stability of the SRFs per instrument (gate G0(b)); L1A prompts task 4, refreshed from
Phase 0b task 11.

Input: the per-sequence fits of ``phase0b_fit_all`` (both halves of the split: this
tests the instruments and builds nothing).  Widths are Gaussian, veil 0.  Each
sequence's FWHM(lambda) is the quadratic through its 10 nm windows with equal weights,
as the SRF table will be (JXP, Q&A Task 3); ``max_std_w`` gives the spread with the
fit-error weights.  For one sequence that curve is noisy, since a single poor window
moves it, so each test is repeated on the **width anomaly**: the median over the
windows of FWHM minus the clear-sky median of that window in its group.

1. **Stability** (``phase0_stability.csv``): FWHM at 400, 500, 600 and 700 nm and the
   L - E centroid offset, mean, sd and range per instrument x calibration period,
   against 0.2 nm.
2. **Trends** (``_trends.csv``): slopes against SZA, ``ld_ed_750``, season and time,
   singly per group; ``_joint.csv``: SZA and ``ld_ed_750`` together, pooled over the
   groups after removing each group's mean.
3. **Pairs** (``_pairs.csv``): recalibrations, 122302 at two sites, two instruments at
   one site; all sequences and clear ones only.
4. **Scans** (``_scans.csv``): sd of the six scans about their mean, against the sd
   between sequences.
5. **Sky classes** (``_sky.csv``): the width anomaly per class.  With the veil
   at 0 and free.
6. **Ld against Lu** (``_lu_ld.csv``): the same paired statistic, Lu - Ld.
7. **Low sun** (``_lowsun.csv``, ``_noise.csv``): ``srfcal.calibrate_srf``'s low-blue
   criteria on the real E, sequence means and single scans; and, with ``--noise``, the
   30 lowest-sun E with noise added down to a blue S/N of 25.

Figures in ``figs/l1a/``.  The functions ``per_sequence``, ``group_stats``, ``trends``,
``pairs`` and ``figures`` are also used by ``phase0c_release2_srf``.

Run from the repository root::

    python -m hypernet.wiggles.phase0b_stability [--noise]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
import warnings  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import srf, srfcal, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import FIGDIR, OUT, WIGGLES_DIR  # noqa: E402

FIG_L1A = os.path.join(WIGGLES_DIR, 'figs', 'l1a')

LAMS = (400, 500, 600, 700)
CRITERION = 0.2   # nm, G0(b)
#: Categorical palette slots in fixed order (dataviz reference palette).
SLOTS = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#e87ba4', '#008300', '#4a3aa7',
         '#e34948']
#: One marker per sky class (whn_l1a.SKY_CLASSES; task 8e).
SKY_MARKERS = {'clear': 'o', 'cloudy': 's', 'overcast': '^', 'broken': 'D'}

#: The plan's pair comparisons.  Each side selects sequences by any of
#: system_id, site_code, cal_period; 'first'/'last' pick the earliest/latest
#: calibration period present for that instrument.
PAIRS = [
    ('122304 recalibration', dict(system_id='HYPSTAR_122304', cal_period='first'),
     dict(system_id='HYPSTAR_122304', cal_period='last')),
    ('121222 recalibration', dict(system_id='HYPSTAR_121222', cal_period='first'),
     dict(system_id='HYPSTAR_121222', cal_period='last')),
    ('122302 BEFR vs THFR (site)', dict(system_id='HYPSTAR_122302', site_code='BEFR'),
     dict(system_id='HYPSTAR_122302', site_code='THFR')),
    # 122305 ran between the two 122304 calibration periods: compare with each
    ('VEIT 122304 pre-recal vs 122305',
     dict(system_id='HYPSTAR_122304', site_code='VEIT', cal_period='first'),
     dict(system_id='HYPSTAR_122305', site_code='VEIT')),
    ('VEIT 122304 post-recal vs 122305',
     dict(system_id='HYPSTAR_122304', site_code='VEIT', cal_period='last'),
     dict(system_id='HYPSTAR_122305', site_code='VEIT')),
    ('GAIT 121222 vs 120242', dict(system_id='HYPSTAR_121222', site_code='GAIT'),
     dict(system_id='HYPSTAR_120242', site_code='GAIT')),
    ('MAFR 121231 vs 122303', dict(system_id='HYPSTAR_121231', site_code='MAFR'),
     dict(system_id='HYPSTAR_122303', site_code='MAFR')),
]


def per_sequence(models, method):
    """One row per sequence: FWHM per channel at LAMS, Ld - E, offsets."""
    m = models[models['method'] == method]
    keys = ['site_code', 'sequence_time', 'system_id', 'cal_period', 'sza_l1a', 'sky',
            'month', 'water_type']
    keys += [k for k in ('ld_ed_750', 'ed_cv_750') if k in m]
    rows = []
    for k, g in m.groupby(['site_code', 'sequence_time', 'system_id', 'cal_period'],
                          dropna=False):
        g = g.set_index('channel')
        r = {c: g[c].iloc[0] for c in keys}
        for ch in g.index:
            for lam in LAMS + (450,):
                r['fwhm_%d_%s' % (lam, ch)] = g.loc[ch, 'fwhm_%d' % lam] \
                    if 'fwhm_%d' % lam in g else np.nan
                r['fwhm_%d_err_%s' % (lam, ch)] = g.loc[ch, 'fwhm_%d_err' % lam] \
                    if 'fwhm_%d_err' % lam in g else np.nan
            r['offset_' + ch] = g.loc[ch, 'offset']
            r['offset_err_' + ch] = g.loc[ch, 'offset_err']
        for ch in ('Ld', 'Lu'):
            if ch in g.index and 'E' in g.index:
                r['dfwhm_450_%s_E' % ch] = r['fwhm_450_' + ch] - r['fwhm_450_E']
                r['doffset_%s_E' % ch] = r['offset_' + ch] - r['offset_E']
        rows.append(r)
    s = pd.DataFrame(rows)
    t = pd.to_datetime(s['sequence_time'], format='%Y%m%dT%H%M')
    s['date'] = t
    s['year'] = t.dt.year + (t.dt.dayofyear - 1) / 365.25
    s['sky'] = s['sky'].fillna('untagged')
    return s


def group_stats(s):
    """Per instrument x cal period x channel: mean, std, range, pass/fail."""
    rows = []
    for (inst, cal), g in s.groupby(['system_id', 'cal_period'], dropna=False):
        for ch in ('E', 'Ld', 'Lu'):
            r = dict(system_id=inst, cal_period=cal, channel=ch, n=len(g),
                     sites=','.join(sorted(g['site_code'].unique())))
            stds = []
            for lam in LAMS:
                v = g.get('fwhm_%d_%s' % (lam, ch), pd.Series(dtype=float)).dropna()
                r['fwhm_%d_mean' % lam] = v.mean()
                r['fwhm_%d_std' % lam] = v.std(ddof=1) if len(v) > 1 else np.nan
                r['fwhm_%d_range' % lam] = v.max() - v.min() if len(v) else np.nan
                stds.append(r['fwhm_%d_std' % lam])
            r['max_std'] = np.nanmax(stds) if np.any(np.isfinite(stds)) else np.nan
            r['passes_0p2'] = bool(r['max_std'] < CRITERION) if np.isfinite(r['max_std']) \
                else None
            if ch != 'E':
                d = g.get('doffset_%s_E' % ch, pd.Series(dtype=float)).dropna()
                r['offset_L_E_mean'] = d.mean()
                r['offset_L_E_std'] = d.std(ddof=1) if len(d) > 1 else np.nan
                dd = g.get('dfwhm_450_%s_E' % ch, pd.Series(dtype=float)).dropna()
                r['dfwhm_450_L_E_mean'] = dd.mean()
                r['dfwhm_450_L_E_std'] = dd.std(ddof=1) if len(dd) > 1 else np.nan
            rows.append(r)
    return pd.DataFrame(rows)


def _slope(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    if m.sum() < 4 or np.ptp(x[m]) == 0:
        return np.nan, np.nan
    A = np.column_stack([np.ones(m.sum()), x[m]])
    c, res, *_ = np.linalg.lstsq(A, y[m], rcond=None)
    dof = m.sum() - 2
    s2 = np.sum((y[m] - A @ c) ** 2) / dof
    cov = s2 * np.linalg.inv(A.T @ A)
    return c[1], np.sqrt(cov[1, 1])


def trends(s):
    """Slopes of FWHM(600) (E, Ld) and Ld - E at 450 nm vs SZA, season, time."""
    rows = []
    season = np.cos(2 * np.pi * (s['month'].astype(float) - 6.5) / 12)  # +1 in June/July
    for (inst, cal), g in s.groupby(['system_id', 'cal_period'], dropna=False):
        gi = g.index
        for q in ('fwhm_600_E', 'fwhm_600_Ld', 'dfwhm_450_Ld_E', 'doffset_Ld_E'):
            if q not in g:
                continue
            y = g[q].values.astype(float)
            r = dict(system_id=inst, cal_period=cal, quantity=q, n=int(np.isfinite(y).sum()))
            xs = [('sza', g['sza_l1a'].values.astype(float)),
                  ('season', season.loc[gi].values), ('year', g['year'].values)]
            if 'ld_ed_750' in g:                       # task 8e: the sky index
                xs.append(('sky', g['ld_ed_750'].values.astype(float)))
            for name, x in xs:
                r['slope_' + name], r['slope_%s_err' % name] = _slope(x, y)
            for sky, h in g.groupby('sky'):
                r['mean_sky_' + sky] = h[q].mean()
            rows.append(r)
    return pd.DataFrame(rows)


def _select(s, sel):
    g = s.copy()
    for k in ('system_id', 'site_code'):
        if k in sel:
            g = g[g[k] == sel[k]]
    if 'cal_period' in sel and len(g):
        cals = sorted(g['cal_period'].dropna().unique(),
                      key=lambda c: c.split('/')[-1])
        if len(cals) < 2 and sel['cal_period'] in ('first', 'last'):
            return g.iloc[0:0]
        pick = cals[0] if sel['cal_period'] == 'first' else (
            cals[-1] if sel['cal_period'] == 'last' else sel['cal_period'])
        g = g[g['cal_period'] == pick]
    return g


def pairs(s):
    rows = []
    for name, a, b in PAIRS:
        ga, gb = _select(s, a), _select(s, b)
        for q in ['fwhm_%d_%s' % (lam, ch) for ch in ('E', 'Ld') for lam in LAMS] + \
                ['dfwhm_450_Ld_E', 'doffset_Ld_E']:
            va = ga.get(q, pd.Series(dtype=float)).dropna()
            vb = gb.get(q, pd.Series(dtype=float)).dropna()
            r = dict(pair=name, quantity=q, n_a=len(va), n_b=len(vb),
                     cal_a=','.join(ga['cal_period'].dropna().unique()),
                     cal_b=','.join(gb['cal_period'].dropna().unique()))
            if len(va) >= 2 and len(vb) >= 2:
                d = vb.mean() - va.mean()
                e = np.hypot(va.std(ddof=1) / np.sqrt(len(va)), vb.std(ddof=1) / np.sqrt(len(vb)))
                r.update(mean_a=va.mean(), mean_b=vb.mean(), diff=d, err=e, z=d / e)
            rows.append(r)
    return pd.DataFrame(rows)


def figures(s, prefix='stability', label='template fits', outdir=FIGDIR, sky=False):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    insts = sorted(s['system_id'].dropna().unique())
    col = {k: SLOTS[i % len(SLOTS)] for i, k in enumerate(insts)}
    panels = [('fwhm_600_E', 'FWHM_E at 600 nm (nm)'), ('fwhm_600_Ld', 'FWHM_Ld at 600 nm (nm)'),
              ('dfwhm_450_Ld_E', 'FWHM_Ld − FWHM_E at 450 nm (nm)'),
              ('doffset_Ld_E', 'centroid offset Ld − E (nm)')]
    xs = [('sza_l1a', 'SZA (deg)', prefix + '_vs_sza.png'),
          ('date', 'date', prefix + '_vs_time.png')]
    if sky:
        xs += [('ld_ed_750', 'Ld/Ed at 750 nm (clear < 0.05)', prefix + '_vs_sky.png'),
               ('month', 'month', prefix + '_vs_month.png')]
    for xname, xlab, fname in xs:
        fig, axs = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True)
        for ax, (q, lab) in zip(axs.ravel(), panels):
            for inst in insts:
                g = s[s['system_id'] == inst]
                for sky, h in g.groupby('sky'):
                    ax.plot(h[xname], h[q], ls='', marker=SKY_MARKERS.get(sky, 'D'), ms=7,
                            color=col[inst], mfc=col[inst] if sky != 'untagged' else 'white',
                            label=None)
            ax.set_ylabel(lab, fontsize=9)
            ax.grid(alpha=0.25, lw=0.6)
            ax.spines[['top', 'right']].set_visible(False)
            ax.tick_params(labelsize=8.5)
        for ax in axs[1]:
            ax.set_xlabel(xlab)
        from matplotlib.lines import Line2D
        h = [Line2D([], [], ls='', marker='o', ms=7, color=col[i], label=i.replace('HYPSTAR_', ''))
             for i in insts]
        h += [Line2D([], [], ls='', marker=m, ms=7, color='#555', label=k)
              for k, m in SKY_MARKERS.items()]
        h += [Line2D([], [], ls='', marker='o', ms=7, mfc='white', mec='#555', label='sky untagged')]
        fig.suptitle('SRF stability per instrument (%s; n = %d sequences)' % (label, len(s)),
                     fontsize=10.5, y=0.995)
        fig.legend(handles=h, loc='upper center', bbox_to_anchor=(0.5, 0.965),
                   ncol=min(len(h), 7), frameon=False, fontsize=8.5)
        fig.tight_layout(rect=(0, 0, 1, 0.89))
        fig.savefig(os.path.join(outdir, fname), dpi=150)
        plt.close(fig)


# --- L1A additions (task 4) ---------------------------------------------------------

GROUP = ['system_id', 'cal_period']
SEQ = ['site_code', 'sequence_time']
LAM_CHECK = (400, 410, 450, 500, 600, 700)
TOL_E = 0.07   # nm, the accuracy FWHM_E needs (gate G1)
#: nm, ``srfcal.MAX_FWHM_ERR`` as it was when this was run; its result (20 % of good
#: sequences flagged) is why it is now 0.07 (Q&A Task 4).
ERR_LIMIT = 0.05
SNR_LEVELS = (200., 100., 50., 25.)
NOISE = os.path.join(OUT, 'lowsun_noise.parquet')


def equal_weight(t, by):
    """FWHM at LAM_CHECK per group of ``by`` from the windows ``t``, equal weights."""
    rows = []
    for k, g in t[t['ok'].astype(bool)].groupby(by):
        c, _ = srf.fit_fwhm_model(g['lam_air'].values, g['fwhm'].values,
                                  np.full(len(g), 0.05))
        rows.append(dict(zip(by, k), **{'fwhm_%d' % x: float(srf.fwhm_at(x, c))
                                        for x in LAM_CHECK}))
    return pd.DataFrame(rows)


def anomaly(t, by, ref=None):
    """Width anomaly per group of ``by``: median over the windows of FWHM minus the
    clear-sky median of the same window, channel and instrument group in ``ref``."""
    ref = t if ref is None else ref
    k = GROUP + ['channel', 'name']
    c = ref[ref['ok'].astype(bool) & (ref['sky'] == 'clear')]
    m = c.groupby(k)['fwhm'].median().rename('ref').reset_index()
    d = t[t['ok'].astype(bool)].merge(m, on=k)
    d['anom'] = d['fwhm'] - d['ref']
    blue = d[(d['lam_center'] >= 390) & (d['lam_center'] <= 450)]
    red = d[d['lam_center'] > 550]
    return pd.concat([d.groupby(by)['anom'].median().rename('anom'),
                      blue.groupby(by)['anom'].median().rename('anom_blue'),
                      red.groupby(by)['anom'].median().rename('anom_red')],
                     axis=1).reset_index()


def add_anomaly(s, t):
    """Columns ``anom{,_blue,_red}_<channel>`` (veil 0) and ``anomv_...`` (veil free)."""
    for fit, pre in (('gauss', 'anom'), ('veil', 'anomv')):
        a = anomaly(t[t['fit'] == fit], SEQ + ['channel'])
        a = a.pivot(index=SEQ, columns='channel', values=['anom', 'anom_blue', 'anom_red'])
        a.columns = ['%s_%s' % (c.replace('anom', pre), ch) for c, ch in a.columns]
        s = s.merge(a.reset_index(), on=SEQ, how='left')
    return s


def pairs_windows(t, n_boot=500):
    """Group B minus group A from the windows: the difference of the per-window medians,
    then the median over the windows; errors from a bootstrap over the sequences."""
    warnings.filterwarnings('ignore', 'All-NaN slice')  # a window absent from a resample
    rows, rng = [], np.random.default_rng(0)
    g = t[(t['fit'] == 'gauss') & t['ok'].astype(bool)]
    for name, a, b in PAIRS:
        for ch in ('E', 'Ld', 'Lu'):
            for sky in ('all', 'clear'):
                u = g[(g['channel'] == ch) & ((g['sky'] == 'clear') | (sky == 'all'))]
                A, B = (_select(u, x).pivot_table(index=SEQ, columns='name', values=['fwhm', 'dlam'])
                        for x in (a, b))
                r = dict(pair=name, channel=ch, sky=sky, n_a=len(A), n_b=len(B))
                for q in ('fwhm', 'dlam'):
                    x, y = A[q], B[q].reindex(columns=A[q].columns)
                    x, y = x.values, y.values
                    d = np.nanmedian(y, axis=0) - np.nanmedian(x, axis=0)
                    bs = [np.nanmedian(np.nanmedian(y[rng.integers(0, len(y), len(y))], axis=0) -
                                       np.nanmedian(x[rng.integers(0, len(x), len(x))], axis=0))
                          for _ in range(n_boot)]
                    r['d_' + q], r['d_%s_err' % q] = np.nanmedian(d), np.nanstd(bs)
                rows.append(r)
    return pd.DataFrame(rows)


def joint_trends(s):
    """SZA and ld_ed_750 fitted together, pooled over groups with the group means
    removed.  Errors from a bootstrap over sequences."""
    rows, rng = [], np.random.default_rng(0)
    for q in ('fwhm_400_E', 'fwhm_600_E', 'fwhm_400_Ld', 'fwhm_600_Ld', 'fwhm_600_Lu',
              'dfwhm_450_Ld_E', 'anom_E', 'anom_blue_E', 'anom_red_E', 'anom_Ld',
              'anom_blue_Ld', 'anom_red_Ld', 'anomv_Ld', 'anomv_red_Ld', 'anom_Lu', 'anomv_Lu',
              'doffset_Ld_E', 'doffset_Lu_E'):
        d = s[GROUP + [q, 'sza_l1a', 'ld_ed_750']].dropna().reset_index(drop=True)

        def fit(x):
            z = x[[q, 'sza_l1a', 'ld_ed_750']] - \
                x.groupby(GROUP)[[q, 'sza_l1a', 'ld_ed_750']].transform('mean')
            return np.linalg.lstsq(z[['sza_l1a', 'ld_ed_750']].values, z[q].values,
                                   rcond=None)[0]
        c = fit(d)
        b = np.array([fit(d.iloc[rng.integers(0, len(d), len(d))]) for _ in range(300)])
        e = b.std(axis=0)
        rows.append(dict(quantity=q, n=len(d), per_10deg=10 * c[0], per_10deg_err=10 * e[0],
                         per_0p1_sky=0.1 * c[1], per_0p1_sky_err=0.1 * e[1]))
    return pd.DataFrame(rows)


def scan_spread(scan_t, s):
    """Within-sequence sd over the scans (pooled) against the sd between sequences."""
    w = equal_weight(scan_t, GROUP + SEQ + ['channel', 'scan'])
    rows = []
    for (inst, cal, ch), g in w.groupby(GROUP + ['channel']):
        h = s[(s['system_id'] == inst) & (s['cal_period'] == cal)]
        r = dict(system_id=inst, cal_period=cal, channel=ch, n_seq=len(h))
        for x in LAMS:
            v = g.groupby(SEQ)['fwhm_%d' % x].var(ddof=1)
            r['sd_scan_%d' % x] = np.sqrt(v.mean())
            r['sd_seq_%d' % x] = h['fwhm_%d_%s' % (x, ch)].std(ddof=1)
            r['noise_frac_%d' % x] = v.mean() / 6 / r['sd_seq_%d' % x] ** 2
        rows.append(r)
    return pd.DataFrame(rows)


def _summ(v):
    v = v.dropna()
    return pd.Series(dict(n=len(v), mean=v.mean(), sd=v.std(ddof=1),
                          err=v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan))


def sky_classes(t):
    """Mean width anomaly per channel, veil treatment and sky class, all instruments."""
    rows = []
    for fit, lab in (('gauss', 'veil 0'), ('veil', 'veil free')):
        a = anomaly(t[t['fit'] == fit], GROUP + SEQ + ['channel', 'sky'])
        for (ch, sky), g in a.groupby(['channel', 'sky']):
            b = _summ(g['anom_blue'])
            rows.append(dict(channel=ch, fit=lab, sky=sky, **_summ(g['anom']),
                             mean_blue=b['mean'], err_blue=b['err']))
    return pd.DataFrame(rows)


def lu_ld(t):
    """Lu - Ld width per sequence (median over the common windows), and dlam."""
    rows = []
    for fit, lab in (('gauss', 'veil 0'), ('veil', 'veil free')):
        g = t[(t['fit'] == fit) & t['ok'].astype(bool)]
        k = GROUP + SEQ + ['name', 'sky', 'water_type', 'lam_center']
        m = g[g['channel'] == 'Lu'].merge(g[g['channel'] == 'Ld'], on=k,
                                          suffixes=('_u', '_d'))
        m['dw'], m['dl'] = m['fwhm_u'] - m['fwhm_d'], m['dlam_u'] - m['dlam_d']
        m['blue'] = m['dw'].where(m['lam_center'] <= 500)
        m['red'] = m['dw'].where(m['lam_center'] > 600)
        q = m.groupby(GROUP + SEQ + ['sky', 'water_type'], dropna=False)[
            ['dw', 'blue', 'red', 'dl']].median().reset_index()
        for by in (GROUP, ['water_type'], ['sky'], None):
            for key, h in ([('all', q)] if by is None else q.groupby(by)):
                name = key if isinstance(key, str) else '@'.join(key)
                r = dict(fit=lab, by='all' if by is None else by[0], group=name, n=len(h))
                for c, o in (('dw', 'dfwhm'), ('blue', 'dfwhm_le500'),
                             ('red', 'dfwhm_gt600'), ('dl', 'doffset')):
                    z = _summ(h[c])
                    r[o], r[o + '_err'], r[o + '_sd'] = z['mean'], z['err'], z['sd']
                rows.append(r)
    return pd.DataFrame(rows)


def low_blue(models, t, by):
    """``calibrate_srf``'s low-blue criteria from the stored fits (same constants)."""
    m = models[(models['channel'] == 'E') & (models['method'] == 'template')].copy()
    x = (srfcal.LAM_BLUE_CHECK - m['lam_ref']) / m['lam_scale']
    A = np.stack([np.ones(len(m)), x, x ** 2], axis=1)
    cov = np.array([np.reshape(c, (3, 3)) for c in m['cov']])
    m['fwhm_err_blue'] = np.sqrt(np.einsum('ni,nij,nj->n', A, cov, A))
    m['fwhm_410'] = np.sum(A * m[['c0', 'c1', 'c2']].values, axis=1)
    g = t[(t['channel'] == 'E') & t['ok'].astype(bool) &
          t['lam_center'].between(*srfcal.BLUE)]
    m = m.merge(g.groupby(by).size().rename('n_blue').reset_index(), on=by, how='left')
    ref = m[m['sky'] == 'clear'].groupby(GROUP)['fwhm_410'].median().rename('ref')
    m = m.merge(ref.reset_index(), on=GROUP)
    m['dev'] = m['fwhm_410'] - m['ref']
    m['flag_windows'] = m['n_blue'].fillna(0) < srfcal.MIN_BLUE_WINDOWS
    m['flag_err'] = ~(m['fwhm_err_blue'] <= ERR_LIMIT)
    m['flag_snr'] = m['snr_blue'] < srfcal.MIN_BLUE_SNR
    m['flag'] = m['flag_windows'] | m['flag_err'] | m['flag_snr']
    return m


def low_sun_table(seq, scan):
    """Flag rates and width deviations by SZA bin, and for flagged / unflagged."""
    rows = []
    for lab, m in (('sequence mean', seq), ('single scan', scan)):
        bins = pd.cut(m['sza_l1a'], [0, 40, 55, 65, 80]).astype(str)
        sets = [('SZA ' + b, m[bins == b]) for b in sorted(bins.unique())]
        sets += [('flagged', m[m['flag']]), ('not flagged', m[~m['flag']]), ('all', m)]
        for name, g in sets:
            rows.append(dict(
                level=lab, subset=name, n=len(g), snr_blue_min=g['snr_blue'].min(),
                snr_blue_med=g['snr_blue'].median(), fwhm_err_blue_med=g['fwhm_err_blue'].median(),
                frac_flag=g['flag'].mean(), frac_flag_snr=g['flag_snr'].mean(),
                frac_flag_err=g['flag_err'].mean(), frac_flag_windows=g['flag_windows'].mean(),
                dev_mean=g['dev'].mean(), dev_sd=g['dev'].std(ddof=1),
                frac_dev_gt_tol=(g['dev'].abs() > TOL_E).mean() if len(g) else np.nan,
                frac_err_gt_tol=(~(g['fwhm_err_blue'] <= TOL_E)).mean()))
    return pd.DataFrame(rows)


def _noise_one(r):
    irr = whn_l1a.load_l1a_irr(r['L1A_IRR'])
    ref = whn_srf.load_reference('air')
    w = irr['wave']
    mean, e, _ = srf.scan_errors(irr['scans'], flatten_px=whn_srf.FLATTEN_PX)
    rng = np.random.default_rng(int(r['sequence_time'][:8]) + int(r['sequence_time'][9:]))
    b = (w >= srfcal.BLUE[0]) & (w <= srfcal.BLUE[1])
    snr0 = float(np.nanmedian(mean[b] / e[b]))
    m0 = srfcal.calibrate_srf(w, mean, err=e, ref=ref)
    rows = [dict(target=np.nan, snr=snr0, dev=0., err_blue=m0.meta['fwhm_err_blue'],
                 flag=not m0.meta['ok'])]
    for snr in SNR_LEVELS:
        f = snr0 / snr        # every error f times larger, white noise to match
        y = mean + np.nan_to_num(e) * np.sqrt(f ** 2 - 1) * rng.standard_normal(w.size)
        m = srfcal.calibrate_srf(w, y, err=e * f, ref=ref)
        rows.append(dict(target=snr, snr=m.meta['blue_snr'],
                         dev=float(m.fwhm(410.) - m0.fwhm(410.)),
                         err_blue=m.meta['fwhm_err_blue'], flag=not m.meta['ok'],
                         flags=','.join(m.meta['flags'])))
    return pd.DataFrame(rows).assign(**{k: r[k] for k in GROUP + SEQ + ['sza_l1a']})


def noise_run(n=30, workers=14):
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    d = idx[idx['status'] == 'delivered'].nlargest(n, 'sza_l1a')
    with get_context('spawn').Pool(workers) as pool:
        pd.concat(pool.map(_noise_one, d.to_dict('records'), chunksize=1),
                  ignore_index=True).to_parquet(NOISE)


def noise_table(v):
    """Deviation of FWHM(410) from the undegraded fit, by blue S/N."""
    return v.fillna({'target': 999.}).groupby('target').apply(lambda g: pd.Series(dict(
        n=len(g), snr_med=g['snr'].median(), dev_med=g['dev'].median(),
        dev_rms=np.sqrt(np.mean(g['dev'] ** 2)),
        frac_dev_gt_tol=(g['dev'].abs() > TOL_E).mean(),
        err_blue_med=g['err_blue'].median(),
        frac_err_gt_max=(~(g['err_blue'] <= ERR_LIMIT)).mean(),
        frac_err_gt_tol=(~(g['err_blue'] <= TOL_E)).mean(),
        frac_flag=g['flag'].mean())), include_groups=False).reset_index().rename(
            columns={'target': 'target_snr'}).replace({'target_snr': {999.: np.nan}})


def figure_l1a(sky, ll, seq, nz):
    """Sky-class anomaly, Lu - Ld, and the low-blue check."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator
    fig, axs = plt.subplots(2, 2, figsize=(11, 8))
    order = ['clear', 'cloudy', 'broken', 'overcast']
    ax = axs[0, 0]
    for i, (ch, fit, c, mk) in enumerate((
            ('E', 'veil 0', SLOTS[0], 'o'), ('Ld', 'veil 0', SLOTS[1], 'o'),
            ('Ld', 'veil free', SLOTS[1], 's'), ('Lu', 'veil 0', SLOTS[2], 'o'),
            ('Lu', 'veil free', SLOTS[2], 's'))):
        g = sky[(sky['channel'] == ch) & (sky['fit'] == fit)].set_index('sky').reindex(order)
        ax.errorbar(np.arange(4) + 0.13 * (i - 2), g['mean'], g['err'], ls='', marker=mk,
                    color=c, mfc=c if fit == 'veil 0' else 'white', ms=7, label=ch + ', ' + fit)
    n = sky[(sky['channel'] == 'E')].set_index('sky')['n'].reindex(order)
    ax.set_xticks(range(4), ['%s\n(n = %d)' % (o, n[o]) for o in order])
    ax.set_ylabel('FWHM minus clear-sky median (nm)')
    ax.set_title('Width by sky class', fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax = axs[0, 1]
    for k, (fit, c) in enumerate((('veil 0', SLOTS[0]), ('veil free', SLOTS[1]))):
        g = ll[(ll['fit'] == fit) & (ll['by'] == 'system_id')]
        ax.errorbar(g['dfwhm'], np.arange(len(g)) + 0.2 * k - 0.1, xerr=g['dfwhm_sd'], ls='',
                    marker='o', color=c, ms=7, label=fit)
    lab = [x.replace('HYPSTAR_', '').split('/')[0].replace('@', '\n') for x in g['group']]
    ax.set_yticks(range(len(g)), lab, fontsize=8)
    ax.set_ylim(-0.6, len(g) + 0.4)
    ax.set_xlabel('FWHM_Lu − FWHM_Ld (nm); bars: sd between sequences')
    ax.set_title('Lu against Ld, same sequences', fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax = axs[1, 0]
    for f, c, lb in ((False, SLOTS[0], 'passes'), (True, SLOTS[1], 'flagged low_blue_signal')):
        g = seq[seq['flag'] == f]
        ax.plot(g['sza_l1a'], g['dev'], ls='', marker='o', ms=5, color=c, alpha=0.8, label=lb)
    for y in (-TOL_E, TOL_E):
        ax.axhline(y, color='#555', lw=0.8, ls='--')
    ax.set_xlabel('SZA (deg)')
    ax.set_ylabel('FWHM_E(410 nm) minus group median (nm)')
    ax.set_title('Low-sun E, sequence means (dashed: ±0.07 nm)', fontsize=10)
    ax.legend(frameon=False, fontsize=8)
    ax = axs[1, 1]
    if nz is not None:
        g = nz.dropna(subset=['target_snr'])
        ax.plot(g['snr_med'], g['dev_rms'], marker='o', color=SLOTS[0],
                label='rms change of FWHM_E(410)')
        ax.plot(nz['snr_med'], nz['err_blue_med'], marker='s', color=SLOTS[1],
                label='median quoted error')
        ax.axhline(ERR_LIMIT, color='#555', lw=0.8, ls='--')
        ax.axvline(srfcal.MIN_BLUE_SNR, color='#555', lw=0.8, ls='--')
        ax.set_xscale('log')
        ax.set_yscale('log')
        for axis, tk in ((ax.xaxis, (25, 50, 100, 200, 400)),
                         (ax.yaxis, (0.02, 0.05, 0.1, 0.2, 0.3))):
            axis.set_major_locator(FixedLocator(tk))
            axis.set_major_formatter(FormatStrFormatter('%g'))
            axis.set_minor_locator(NullLocator())
        ax.set_xlabel('S/N of E over 390-450 nm')
        ax.set_ylabel('nm')
        ax.set_title('Noise added to the 30 lowest-sun E (dashed: thresholds)', fontsize=10)
        ax.legend(frameon=False, fontsize=8)
    for ax in axs.ravel():
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
        ax.axhline(0, color='#999', lw=0.6) if ax is axs[0, 0] else None
    axs[0, 1].axvline(0, color='#999', lw=0.6)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_L1A, 'stability_sky_lu_lowsun.png'), dpi=150)
    plt.close(fig)


def load(name):
    return pd.read_parquet(os.path.join(OUT, name + '.parquet'))


def main(argv=None):
    ap = argparse.ArgumentParser(description='SRF stability from the L1A fits')
    ap.add_argument('--noise', action='store_true', help='(re)make the added-noise fits')
    a = ap.parse_args(argv)
    if a.noise:
        noise_run()
    models, t, scan_t = load('srf_models'), load('template_fits'), load('scan_template')
    scan_m = load('scan_models')
    # equal-weight widths replace the stored ones; offsets are the stored ones
    g = models[models['method'] == 'template']
    k = SEQ + ['channel']
    w = equal_weight(t[t['fit'] == 'gauss'], k)
    cols = [c for c in w if c.startswith('fwhm_') and c in g]
    eq = g.drop(columns=cols).merge(w[k + cols], on=k, how='left')
    s, sw = per_sequence(eq, 'template'), per_sequence(models, 'template')
    s = add_anomaly(s, t)
    st = group_stats(s)
    for i, x in st.iterrows():
        h = s[(s['system_id'] == x['system_id']) & (s['cal_period'] == x['cal_period'])]
        v = h['anom_' + x['channel']]
        st.loc[i, ['anom_std', 'anom_range']] = v.std(ddof=1), v.max() - v.min()
    st['max_std_w'] = group_stats(sw)['max_std']
    tr, jt = trends(s), joint_trends(s)
    pr = pd.concat([pairs(s).assign(sky='all'),
                    pairs(s[s['sky'] == 'clear']).assign(sky='clear')], ignore_index=True)
    pw = pairs_windows(t)
    sc, sk, ll = scan_spread(scan_t, s), sky_classes(t), lu_ld(t)
    seq = low_blue(models, t[t['fit'] == 'gauss'], SEQ)
    snr = seq[SEQ + ['snr_blue']].assign(snr_blue=seq['snr_blue'] / np.sqrt(6))
    scn = low_blue(scan_m.merge(snr, on=SEQ), scan_t, SEQ + ['scan'])
    ls = low_sun_table(seq, scn)
    nz = noise_table(pd.read_parquet(NOISE)) if os.path.exists(NOISE) else None
    for name, d in (('', st), ('_trends', tr), ('_joint', jt), ('_pairs', pr), ('_pairs_windows', pw),
                    ('_scans', sc),
                    ('_sky', sk), ('_lu_ld', ll), ('_lowsun', ls), ('_noise', nz)):
        if d is not None:
            d.to_csv(os.path.join(WIGGLES_DIR, 'phase0_stability%s.csv' % name), index=False,
                     float_format='%.4f')
    os.makedirs(FIG_L1A, exist_ok=True)
    figures(s, label='L1A, template fits', outdir=FIG_L1A, sky=True)
    figure_l1a(sk, ll, seq, nz)

    pd.set_option('display.width', 230, 'display.max_columns', 40, 'display.max_rows', 200)
    show = lambda d: print(d.to_string(index=False, float_format='%.3f'))  # noqa: E731
    print('1. stability, %d sequences' % len(s))
    show(st[GROUP + ['channel', 'n'] + ['fwhm_%d_mean' % x for x in LAMS] +
            ['fwhm_%d_std' % x for x in LAMS] +
            ['fwhm_400_range', 'fwhm_700_range', 'max_std', 'max_std_w', 'anom_std', 'anom_range', 'offset_L_E_mean',
             'offset_L_E_std']])
    print('\n2. joint slopes')
    show(jt)
    print('   single slopes per group with |z| > 3:')
    for x in ('sza', 'sky', 'season', 'year'):
        z = tr['slope_' + x] / tr['slope_%s_err' % x]
        show(tr.loc[z.abs() > 3, GROUP + ['quantity', 'n', 'slope_' + x,
                                          'slope_%s_err' % x]])
    print('\n3. pairs')
    show(pr[pr['quantity'].isin(['fwhm_400_E', 'fwhm_600_E', 'fwhm_700_E', 'fwhm_400_Ld',
                                 'fwhm_600_Ld', 'fwhm_700_Ld', 'doffset_Ld_E'])][
        ['pair', 'sky', 'quantity', 'n_a', 'n_b', 'diff', 'err', 'z']])
    show(pw)
    print('\n4. scans')
    show(sc[GROUP + ['channel'] + [c for c in sc if c[-3:] in ('400', '600')]])
    print('\n5. sky classes')
    show(sk)
    print('\n6. Lu - Ld')
    show(ll)
    print('\n7. low sun')
    show(ls)
    if nz is not None:
        show(nz)


if __name__ == '__main__':
    main()
