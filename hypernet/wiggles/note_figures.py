"""Figures of the technical note ``reports/wiggles_technical_note.md`` (L1A prompts, task 20b).

Figures 1-5, 7-9 and A1 go to ``reports/figs/note/``.  They show models, response functions,
laboratory lamp lines (Figure 9), scores and uncertainties, no measured field spectrum.  **Figure 6 plots delivered, unreleased spectra.**
It is written outside the repository, to ``$OS_COLOR/hypernet/wiggles/note/``, and checked by
this script only (JXP, Q&A "Task 20a", question 2).

``note_figures.csv`` holds the values in Figures 1 and 3 that no other table has.

Needs the parquet files of Part B and ``note_uncertainty_spectrum.csv``.  Run from the
repository root: ``python -m hypernet.wiggles.note_figures``.
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import edinterp, emod, srf, srftable  # noqa: E402
from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.wiggles import DATA_DIR, OUT, REPO, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase1_instrument import _aggregate  # noqa: E402
from hypernet.wiggles.phase3_recompute import PHASE3, RUN_SETS  # noqa: E402
from hypernet.wiggles.phase3_vs_prediction import PARTNER  # noqa: E402

FIGS = os.path.join(REPO, 'reports', 'figs', 'note')
PRIVATE = os.path.join(os.path.dirname(OUT), 'note')
E_COL, L_COL, BOTH, EQ14, LIN, INK = '#257de0', '#f47230', '#00a888', '#6a4ce2', '#7d7d7d', '#222222'
NARROW = ('HYPSTAR_122302', 'HYPSTAR_122304', 'HYPSTAR_120242')
SAME = ('HYPSTAR_121222', 'HYPSTAR_121231', 'HYPSTAR_122303', 'HYPSTAR_122305')
LINES = {'CaHK': 'Ca H/K', 'G': 'G band', 'Hb': 'Hβ', 'Mgb': 'Mg b', 'NaD': 'Na D', 'Ha': 'Hα'}
N_LINEAR, N_EQ14, N_BOTH = ('linear (today)', 'E SRF on both sides (Ruddick et al. 2023)',
                            'E and L SRFs (this note)')
#: (site, sequence, instrument, water): the test sequences nearest the median excess (task 17)
EXAMPLES = (('VEIT', '20230601T1000', 'HYPSTAR_122304', 'clear water'),
            ('THFR', '20250906T1230', 'HYPSTAR_122302', 'dark water'),
            ('MAFR', '20250616T1145', 'HYPSTAR_121231', 'turbid water'))

plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.alpha': 0.25, 'grid.linewidth': 0.6,
                     'legend.frameon': False, 'legend.fontsize': 9, 'axes.titlesize': 10.5,
                     'axes.titlelocation': 'left', 'text.color': INK, 'axes.labelcolor': INK})


def csv(name):
    return pd.read_csv(os.path.join(WIGGLES_DIR, name + '.csv'))


NUMBERS = []             # (figure, item, value) that no other committed table holds


def save(fig, name):
    fig.tight_layout()
    path = os.path.join(FIGS, name + '.png')
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print('wrote', os.path.relpath(path, REPO))


def grids(inst):
    g = np.load(os.path.join(DATA_DIR, 'hypstar_grids.npz'))
    return g['grid_E_' + inst[-6:]].astype(float), g['grid_L_' + inst[-6:]].astype(float)


def fig1(inst='HYPSTAR_122304', date='20230601T1000'):
    """E, L and their ratio at the G band, from the model irradiance."""
    wE, wL = grids(inst)
    sE, sL = (srftable.srf_for(inst, c, date) for c in ('E', 'Ld'))
    e = emod.emod_for(35.0)
    atE, atL = emod.emod_on_grid(e, wE, sE), emod.emod_on_grid(e, wL, sL)
    res = {N_LINEAR: edinterp.interpolate_ed_to_l(wE, atE, wL, method='linear'),
           N_EQ14: edinterp.interpolate_ed_to_l(wE, atE, wL, emod=e, srf_irr=sE, srf_rad=sL,
                                                method='ruddick2023'),
           N_BOTH: edinterp.interpolate_ed_to_l(wE, atE, wL, emod=e, srf_irr=sE, srf_rad=sL,
                                                method='srf')}
    lo, hi = 420.0, 442.0
    fig, (a, b, c3) = plt.subplots(1, 3, figsize=(16.5, 4.4), width_ratios=(1, 1, 0.62))
    k = (e['lam'] > lo) & (e['lam'] < hi)
    n = np.median(e['E'][k])
    a.plot(e['lam'][k], e['E'][k] / n, color='#dcdcdc', lw=0.5, label='sunlight at 0.01 nm (cut off below)', zorder=1)
    for w, y, c, t in ((wE, atE, E_COL, 'as the irradiance channel E sees it'),
                       (wL, atL, L_COL, 'as the radiance channel L sees it')):
        j = (w > lo) & (w < hi)
        a.plot(w[j], y[j] / n, color=c, lw=2, marker='o', ms=3.5, label=t)
    a.set_ylim(0.6, 1.5)
    a.set_title('(a) The same sunlight in two channels')
    a.set_ylabel('irradiance (relative)')
    a.legend(loc='upper left')
    j = (wL > lo) & (wL < hi)
    for (t, y), c, ls, key in zip(res.items(), (LIN, EQ14, BOTH), ('-', '--', '-'),
                                  ('linear', 'ruddick2023', 'srf')):
        b.plot(wL[j], 100 * (atL[j] / y[j] - 1), color=c, lw=2, ls=ls, label=t)
        NUMBERS.append(('fig1', 'max_error_' + key, np.abs(100 * (atL[j] / y[j] - 1)).max()))
    b.set_title('(b) The wiggle on a perfectly grey (spectrally flat) target')
    b.set_ylabel('error of ρw (%)')
    top = np.abs(100 * (atL[j] / res[N_LINEAR][j] - 1)).max()
    b.set_ylim(-1.25 * top, 2.1 * top)
    b.legend(loc='upper left', title='E moved to the L pixels with')
    # (c) the SRFs of the E and L pixels nearest the G band, on their own axis
    x = np.linspace(424.0, 438.0, 1401)
    cws, fws = {}, {}
    for w, s_, col, nm in ((wE, sE, E_COL, 'E'), (wL, sL, L_COL, 'L')):
        cw = float(w[np.argmin(np.abs(w - 430.79))])
        fw = float(s_.fwhm(cw))
        shape = getattr(s_, 'shape', 'gauss') or 'gauss'
        k = srf.srf_kernel(x - cw, fw / srf.FWHM_PER_SIGMA, shape, getattr(s_, 'shape_par', None))
        c3.plot(x, k / k.max(), color=col, lw=2.2,
                label='%s: central wavelength %.2f nm,\n     SRF width %.2f nm%s' % (
                    nm, cw, fw, ', flat-topped' if shape == 'supergauss' else ''))
        c3.axvline(cw, color=col, lw=1, ls=':')
        cws[nm], fws[nm] = cw, fw
    NUMBERS.extend([('fig1', 'dcw_L_minus_E', cws['L'] - cws['E']),
                    ('fig1', 'dfwhm_L_minus_E', fws['L'] - fws['E'])])
    c3.axvline(430.79, color='#888', lw=1)
    c3.set(xlim=(425.5, 436.5), ylim=(0, 1.5), ylabel='SRF (peak = 1)',
           title='(c) The SRFs of the pixels nearest the G band')
    c3.legend(loc='upper left', fontsize=8.5)
    for ax in (a, b, c3):
        ax.set_xlabel('wavelength (nm)')
    for ax in (a, b):
        ax.axvspan(430.79 - 5, 430.79 + 5, color='#888', alpha=0.10, lw=0)
    save(fig, 'fig1_problem')


def widths(inst, cal):
    """Gaussian window medians and their quadratic, per channel, as the table is built."""
    f = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    f = f[(f['system_id'] == inst) & (f['cal_period'] == cal) & (f['sky'] == 'clear') &
          f['split'].isin(['cal', 'test']) & f['ok'].astype(bool) & (f['fit'] == 'gauss')]
    out = {}
    for c in ('E', 'Ld'):
        g = _aggregate(f[f['channel'] == c])
        out[c] = g, srf.SRFModel.from_lines(c, g.assign(fwhm_err=0.05, mu_err=0.05),
                                            scale_cov=True)
    return out


def fig2():
    """FWHM(lambda) of a narrow-E and an E ~ L instrument, and field against lab."""
    t = srftable.load_srf_table()
    lab = pd.read_csv(os.path.join(DATA_DIR, 'lab_srf.csv'))
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.6), width_ratios=(1, 1, 0.9))
    for ax, inst, cal, ttl in (
            (axs[0], 'HYPSTAR_122304', '2024-11-08/2024-11-12', '(a) 122304: E narrower than L'),
            (axs[1], 'HYPSTAR_122305', '2023-01-27/2023-01-25', '(b) 122305: E and L alike')):
        ep = t[(t['instrument'] == inst) & (t['cal_period'] == cal)]['lab_epoch'].iloc[0]
        lam = np.arange(395, 866)
        for c, lc, col, nm in (('E', 'E', E_COL, 'E (irradiance)'), ('Ld', 'L', L_COL, 'L (radiance)')):
            g, m = widths(inst, cal)[c]
            check = t[(t['instrument'] == inst) & (t['cal_period'] == cal) & (t['channel'] == c)]
            assert abs(float(m.fwhm(550.0)) - check['fwhm_gauss_550'].iloc[0]) < 1e-3
            u = g[g['use_for_srf'].astype(bool)]
            ax.plot(u['lam_air'], u['fwhm'], ls='', marker='o', ms=5, color=col, alpha=0.8)
            ax.plot(lam, m.fwhm(lam), color=col, lw=2)
            ax.plot([], [], color=col, lw=2, label=nm)
            q = lab[(lab['instrument'] == inst) & (lab['epoch'] == ep) & (lab['channel'] == lc) &
                    ~lab['low_snr'] & ~lab['blend'] & lab['lam_ref'].between(395, 900)]
            ax.plot(q['lam_ref'], q['lab_fwhm'], ls='', marker='D', ms=7, mfc='white', mec=col, mew=1.6)
        ax.set_ylim(1.6, 4.0)
        ax.set_title(ttl)
        ax.set_xlabel('wavelength (nm)')
        ax.set_ylabel('SRF width, FWHM (nm)')
        for kw, lb in ((dict(marker='o', ms=5, color='#555'), 'solar lines, median of sequences'),
                       (dict(marker='D', ms=7, mfc='white', mec='#555', mew=1.6), 'lamp lines, laboratory')):
            ax.plot([], [], ls='', label=lb, **kw)
        ax.legend(loc='upper left', ncol=2, fontsize=8.5, columnspacing=1.2)
    ax = axs[2]
    e = t[t['channel'] == 'E']
    for inst in NARROW + SAME:
        g = e[e['instrument'] == inst]
        c = BOTH if inst in NARROW else LIN
        ax.errorbar(g['lab_dfwhm'], g['delta_fwhm'], yerr=1.96 * g['delta_fwhm_err'], ls='', marker='o',
                    ms=8, color=c, lw=1.5, capsize=3)
        for _, r in g.iterrows():
            tag = inst[-6:] + (' (%s)' % r['cal_period'][:4] if len(g) > 1 else '')
            left = tag in ('122305', '121222 (2025)', '121222 (2021)', '122304 (2023)', '122304 (2024)')
            dy = {'122303': 6}.get(tag, -3)
            ax.annotate(tag, (r['lab_dfwhm'], r['delta_fwhm']), xytext=(-9 if left else 9, dy),
                        textcoords='offset points', ha='right' if left else 'left', fontsize=8.5)
    ax.plot([-0.25, 0.65], [-0.25, 0.65], color='#999', lw=1, ls=':')
    ax.axhline(0.15, color='#555', lw=1, ls='--')
    ax.text(0.0, 0.165, 'correct above 0.15 nm', fontsize=8.5)
    ax.set(xlim=(-0.4, 0.65), ylim=(-0.25, 0.65), xlabel='laboratory, lamp lines (nm)',
           ylabel='field, solar lines (nm)', title='(c) SRF width of L minus E, all seven')
    save(fig, 'fig2_widths')


def fig3():
    """Share of the measured line structure that each cause predicts."""
    p = pd.read_parquet(os.path.join(OUT, 'budget_rho2.parquet'))
    fig, axs = plt.subplots(1, 2, figsize=(12.5, 4.4), sharey=True)
    for ax, (cls, ttl) in zip(axs, (('narrow-E', '(a) 120242, 122302, 122304: E narrower'),
                                    ('E ~ L', '(b) The other four: E and L alike'))):
        g = p[p['cls'] == cls]
        for k, (c, col, nm) in enumerate((('rms_H2', BOTH, 'different SRF widths'),
                                          ('rms_H1', EQ14, 'different central wavelengths'))):
            v = (g[c] / g['rms_meas']).groupby(g['group'])
            x = np.arange(len(LINES)) + (k - 0.5) * 0.38
            NUMBERS.extend(('fig3', '%s %s %s' % (cls, c[4:], n), 100 * v.median()[n]) for n in LINES)
            q = np.array([[v.quantile(f)[n] for n in LINES] for f in (0.25, 0.5, 0.75)]) * 100
            ax.bar(x, q[1], 0.35, color=col, label=nm)
            ax.errorbar(x, q[1], yerr=[q[1] - q[0], q[2] - q[1]], ls='', color='#333', lw=1.2, capsize=3)
            if cls == 'narrow-E' and k == 0:
                for a, b in zip(x, q[1]):
                    ax.text(a - 0.03, 2, '%.0f' % b, ha='center', va='bottom', color='white', fontsize=9)
        ax.set_xticks(range(len(LINES)))
        ax.set_xticklabels(LINES.values())
        ax.set_title(ttl)
    axs[0].set_ylabel('predicted / measured line structure (%)')
    axs[0].legend(loc='upper right')
    axs[0].set_ylim(0, 135)
    save(fig, 'fig3_causes')


def fig4():
    """The twin experiment: expected reduction against the width difference."""
    p = csv('phase3_prediction')
    p = p[(p['line'] == 'solar') & (p['h'] == 1) & p['dfwhm'].between(0, 1)]
    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    get = lambda s, m: p[(p['scenario'] == s) & (p['method'] == m)].sort_values('dfwhm')
    g = get('realistic', 'srf')
    g = g[g['dfwhm'] >= 0.1]
    ax.fill_between(g['dfwhm'], 100 * g['reduction_q25'], 100 * g['reduction_q75'], color=BOTH, alpha=0.15, lw=0)
    ax.plot(g['dfwhm'], 100 * g['reduction'], color=BOTH, lw=2.5, marker='o', ms=6,
            label=N_BOTH + ', realistic errors')
    ax.plot(g['dfwhm'], 75 * g['reduction'], color='#c0392b', lw=1.5, ls='--',
            label='the minimum we required: ¾ of it')
    h = get('realistic', 'ruddick2023')
    ax.plot(h['dfwhm'], 100 * h['reduction'], color=EQ14, lw=2.5, marker='s', ms=6, label=N_EQ14)
    ax.axhline(0, color='#444', lw=0.8)
    g0 = csv('phase3_prediction_gate').set_index(['system_id', 'cal_period'])['delta_fwhm']
    for x, y, ha, lab in ((g0['HYPSTAR_122302'].iloc[0], -27, 'right', '120242, 122302'),
                          (g0['HYPSTAR_120242'].iloc[0], None, '', ''),
                          (g0['HYPSTAR_122304'].iloc[1], -35, 'center', '122304 (2024)'),
                          (g0['HYPSTAR_122304'].iloc[0], -27, 'center', '122304 (2023)')):
        ax.plot([x] * 2, [-19, -14], color=INK, lw=2)
        if lab:
            ax.text(x, y, lab, ha=ha, fontsize=8.5)
    ax.text(0.0, -20, 'instruments:', fontsize=8.5)
    ax.set(xlabel='SRF width of L minus SRF width of E, FWHM (nm)', ylim=(-40, 135), xlim=(-0.02, 1.02),
           ylabel='reduction of the line excess (%)')
    ax.legend(loc='upper left')
    save(fig, 'fig4_expected')


def fig5():
    """Measured against predicted; excess at the shared sites."""
    r = csv('phase3_vs_prediction')
    s = r[(r['half'] == 'test') & (r['line'] == 'solar')].set_index(['system_id', 'method'])
    f = csv('phase3_vs_prediction_floor').query("half == 'both'").set_index('system_id')
    fig, (a, b) = plt.subplots(1, 2, figsize=(14, 5.2), width_ratios=(1, 1.15))
    for i, inst in enumerate(NARROW):
        for off, m, c, nm in ((-0.17, 'srf', BOTH, N_BOTH), (0.17, 'ruddick2023', EQ14, N_EQ14)):
            q = s.loc[(inst, m)]
            y = 100 * q['measured']
            a.errorbar(i + off, y, yerr=[[y - 100 * q['lo']], [100 * q['hi'] - y]], marker='o', ms=9,
                       color=c, lw=2, capsize=4, label='measured: ' + nm if i == 0 else None)
            a.annotate(('%.0f %%' % y).replace('-', '−'), (i + off, y), xytext=(10, -4), textcoords='offset points')
            a.plot([i + off - .12, i + off + .12], [100 * q['predicted']] * 2, color='#888', lw=3,
                   label='predicted' if i + off < 0 else None)
            if m == 'srf':
                a.plot([i + off - .12, i + off + .12], [100 * q['minimum']] * 2, color='#c0392b', lw=2,
                       ls='--', label='minimum fixed before the test' if i == 0 else None)
    a.axhline(0, color='#444', lw=0.8)
    a.set_xticks(range(3))
    a.set_xticklabels(['%s\n%d sequences' % (i[-6:], s.loc[(i, 'srf'), 'n']) for i in NARROW])
    a.set(ylim=(-12, 150), xlim=(-0.5, 2.6), ylabel='reduction of the line excess (%)',
          title='(a) Test half: measured against predicted')
    a.legend(loc='upper left')
    m = pd.read_parquet(os.path.join(PHASE3, 'metrics.parquet'))
    m = m[m['h'] == 1].assign(rel=lambda d: 1e3 * d['excess_solar'] / d['rho_level'])
    pos, labs = 0, []
    for x, y in PARTNER.items():
        for inst, meth, c, nm in ((x, 'linear', LIN, 'today'), (x, 'srf', BOTH, 'corrected'),
                                  (y, 'linear', LIN, 'today')):
            v = m[(m['system_id'] == inst) & (m['method'] == meth)]['rel'].values
            b.plot(pos + np.random.default_rng(1).uniform(-.14, .14, v.size), np.clip(v, None, 30), ls='',
                   marker='o', ms=4, alpha=0.4, color=c)
            b.plot([pos - .27, pos + .27], [np.median(v)] * 2, color=INK, lw=3)
            labs.append('%s\n%s' % (inst[-6:], nm))
            pos += 1
        print('  clipped in (b):', int((m[m['system_id'].isin([x, y])]['rel'] > 30).sum()))
    b.axvline(2.5, color='#999', lw=1)
    b.text(1, 29, 'VEIT', ha='center', weight='bold')
    b.text(4, 29, 'GAIT', ha='center', weight='bold')
    b.set_xticks(range(pos))
    b.set_xticklabels(labs)
    b.set(ylim=(-1, 31), ylabel="line excess of ρw'' / ρw (10⁻³ nm⁻²)",
          title='(b) Two instruments at one site (bar: median)')
    assert (f['n'] > 0).all()
    save(fig, 'fig5_result')


def fig6():
    """rho_w and rho_w'' before and after, three delivered sequences.  Outside the repository."""
    os.makedirs(PRIVATE, exist_ok=True)
    fig, axs = plt.subplots(2, 3, figsize=(17, 8), sharex=True)
    for k, (site, t, inst, water) in enumerate(EXAMPLES):
        d = pd.read_parquet(os.path.join(RUN_SETS['holdout_ship'][2], 'rhow', '%s_%s.parquet' % (site, t)),
                            columns=['scan', 'wave', 'nosc_linear', 'nosc_product'])
        d = d[(d['scan'] == -1) & d['wave'].between(392, 900)]
        w = d['wave'].values
        same = np.array_equal(d['nosc_linear'].values, d['nosc_product'].values)
        assert same == (inst in SAME)
        for c, col, nm, lw in (('nosc_linear', LIN, 'linear (today)', 1.6),
                               ('nosc_product', BOTH, 'corrected', 1.1)):
            if same and c == 'nosc_product':
                continue
            y = d[c].values.astype(float)
            axs[0, k].plot(w, y, color=col, lw=lw, label=nm if not same else 'linear, kept as it is')
            axs[1, k].plot(w, 1e4 * wm.second_difference(w, y), color=col, lw=0.7 * lw)
        for ax in axs[:, k]:
            for x in wm.LINES10.values():
                ax.axvspan(x - 5, x + 5, color='#888', alpha=0.12, lw=0)
        axs[0, k].set_title('%s: %s, %s, %s' % (water, site, inst[-6:], t))
        axs[0, k].legend(loc='upper right')
        axs[1, k].set_xlabel('wavelength (nm)')
    axs[0, 0].set_ylabel('ρw, before the NIR correction')
    axs[1, 0].set_ylabel("ρw'' (10⁻⁴ nm⁻²)")
    fig.suptitle('Figure 6.  Unreleased data: not for redistribution', x=0.01, ha='left', fontsize=11)
    fig.tight_layout()
    path = os.path.join(PRIVATE, 'fig6_before_after.png')
    assert not os.path.abspath(path).startswith(REPO)
    fig.savefig(path, dpi=150)
    n = [len(ax.lines) for ax in axs.ravel()]
    ok = all(np.isfinite(ln.get_ydata()).mean() > 0.98 for ax in axs.ravel() for ln in ax.lines)
    lim = all(ln.get_xdata().min() >= 391 and ln.get_xdata().max() <= 901
              for ax in axs.ravel() for ln in ax.lines)
    inside = all(ax.get_ylim()[0] <= np.nanmin(ln.get_ydata()) and ax.get_ylim()[1] >= np.nanmax(
        ln.get_ydata()) for ax in axs.ravel() for ln in ax.lines)
    plt.close(fig)
    print('wrote %s (%d bytes): curves %s, finite %s, x range %s, inside the axes %s'
          % (path, os.path.getsize(path), n, ok, lim, inside))
    assert n == [2, 2, 1, 2, 2, 1] and ok and lim and inside


def fig7():
    """Real features: the red peak, and the level away from the lines."""
    d = pd.read_parquet(os.path.join(PHASE3, 'features.parquet'))
    d = d[(d['split'] == 'test') & (d['method'] == 'srf')]
    g0 = csv('phase3_g3_numbers').set_index('system_id')
    fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 4.6))
    for i, inst in enumerate(('HYPSTAR_122304', 'HYPSTAR_120242')):
        g = d[d['system_id'] == inst]
        h = (g['height'] - g['d_height']).abs()
        se, v = 100 * g['se_height'] / h, 100 * g['d_height'] / h
        a.bar(i, 2 * se.median(), 0.6, bottom=-se.median(), color='#888', alpha=0.2, lw=0,
              label='± scatter between the scans of a sequence' if i == 0 else None)
        a.plot(i + np.random.default_rng(i).uniform(-.12, .12, len(v)), v, ls='', marker='o', ms=6,
               color=BOTH, alpha=0.6, label='change, one sequence' if i == 0 else None)
        a.plot([i - .2, i + .2], [v.median()] * 2, color=INK, lw=3, label='median' if i == 0 else None)
    a.axhline(0, color='#444', lw=0.8)
    a.set_xticks([0, 1])
    a.set_xticklabels(['122304, VEIT', '120242, GAIT'])
    a.set(xlim=(-0.6, 1.6), ylim=(-3.2, 4.2), ylabel='change of the red peak height (%)',
          title='(a) Red peak: ρw at 677-683 nm above its baseline')
    a.legend(loc='upper left')
    m = pd.read_parquet(os.path.join(PHASE3, 'metrics.parquet'))
    m = m[(m['h'] == 1) & (m['split'] == 'test') & (m['method'] == 'srf')]
    for i, inst in enumerate(NARROW):
        v = 1 - m[m['system_id'] == inst]['red_rms_away'].values
        b.plot(i + np.random.default_rng(i).uniform(-.12, .12, v.size), v, ls='', marker='o', ms=6,
               color=BOTH, alpha=0.5)
        b.plot([i - .25, i + .25], [np.median(v)] * 2, color=INK, lw=3, label='median' if i == 0 else None)
        b.plot([i - .3, i + .3], [g0.loc[inst, 'min_away']] * 2, color='#c0392b', lw=2, ls='--',
               label='lowest median allowed' if i == 0 else None)
        assert abs(np.median(v) - g0.loc[inst, 'away_ratio']) < 2e-3
    b.axhline(1, color='#444', lw=0.8)
    b.set_xticks(range(3))
    b.set_xticklabels([i[-6:] for i in NARROW])
    b.set(ylim=(0.6, 1.15), xlim=(-0.6, 2.6), ylabel='level away from lines, corrected / today',
          title='(b) Roughness of ρw away from the lines')
    b.legend(loc='upper left', ncol=2)
    save(fig, 'fig7_features')


def fig8(inst='HYPSTAR_122302'):
    """u(Ed) by source against wavelength."""
    s = csv('note_uncertainty_spectrum').query('system_id == @inst').sort_values('wave')
    q = lambda *c: np.sqrt(sum(s[x] ** 2 for x in c))
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.fill_between(s['wave'], 0.004, s['correction'], color='#999', alpha=0.18, lw=0,
                    label='size of the correction itself')
    for y, c, nm in ((q('random'), L_COL, 'noise of the E scans'),
                     (q('srf_E', 'srf_L', 'weights', 'shape_p'), BOTH, 'SRF width and shape'),
                     (q('scale'), E_COL, 'central wavelengths (wavelength scale)'),
                     (q('emod', 'fine'), EQ14, 'model irradiance')):
        ax.plot(s['wave'], np.where(y > 0.004, y, np.nan), color=c, lw=2, label=nm)
    ax.plot(s['wave'], s['total'], color=INK, lw=2.5, label='total')
    na = np.where(s['not_applied'] > 0.02, s['not_applied'], np.nan)
    ax.plot(s['wave'], na, color='#c0392b', lw=1.8, ls=':',
            label='not corrected: what the method would change there')
    for lo, hi in edinterp.LINEAR_WATER + edinterp.LINEAR_O2:
        ax.axvspan(lo, min(hi, 900), ymin=0.0, ymax=0.025, color='#555', lw=0)
    ax.text(617, 0.0046, 'bars: bands kept on linear', fontsize=8.5, ha='center')
    for n, x in (('Ca H/K', 408), ('G', 431), ('Hβ', 486), ('Mg b', 517), ('Na D', 589), ('Hα', 656),
                 ('O₂-A', 762)):
        ax.text(x, 8.6, n, ha='center', fontsize=9)
    ax.set(yscale='log', ylim=(0.004, 12), xlim=(392, 900), xlabel='wavelength (nm)',
           ylabel='relative uncertainty of Ed (%)')
    ax.set_yticks([0.01, 0.1, 1, 10])
    ax.set_yticklabels(['0.01', '0.1', '1', '10'])
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=3)
    save(fig, 'fig8_uncertainty')


def figA1():
    """The wavelength pattern common to all instruments."""
    p = pd.read_csv(os.path.join(DATA_DIR, 'wavescale_window_pattern.csv'))
    fig, ax = plt.subplots(figsize=(10.5, 4.4))
    ax.bar(p['lam_center'], p['pattern'], 8, color=E_COL, alpha=0.85,
           label='common pattern (removed before the scale is fitted)')
    ax.errorbar(p['lam_center'], p['pattern'], yerr=p['scatter'], ls='', color='#333', lw=1.2, capsize=2,
                label='spread between instruments and channels')
    ax.plot(p['lam_center'], p['pattern_telluric'], ls='', marker='D', ms=6, mfc='white', mec=L_COL, mew=1.8,
            label='with water vapour, O₂ and O₃ in the reference')
    ax.axhline(0, color='#444', lw=0.8)
    ax.set(xlabel='centre of the 10 nm window (nm)', ylabel='apparent wavelength offset (nm)', ylim=(-0.4, 0.55))
    ax.legend(loc='upper right')
    save(fig, 'figA1_pattern')


#: Figure 9: instruments (narrow E; E ~ L), their processor epoch, and the lamp lines shown.
FIG9_INST = (('122304', '2023_01'), ('122305', '2023_01'))
FIG9_LINES = ((435.8328, 'Hg 435.8'), (546.0735, 'Hg 546.1'), (763.5106, 'Ar 763.5'))


def lab_profile(sn, epoch, lam, ch, half_fit=7, half_plot=11):
    """One lamp line of the lab data, normalised: offsets (nm) from the fitted centre, the
    profile, and the fitted super-Gaussian and Gaussian (same FWHM) as functions of offset."""
    from hypernet import labcal
    e = labcal.read_epoch(labcal.epoch_dir(sn, epoch))
    c = e['coefs'][ch]
    wl, pairs = e['lamp']
    y = pairs[e['lamps'].index(labcal.lamp_of_line(lam))][labcal.CHANNELS.index(ch)]
    noise = labcal.noise_of(y, wl)
    px0 = float(labcal.px_of(c, lam))
    f = labcal.fit_line_px(y, px0, noise, half=half_fit)
    lo, hi = int(round(px0)) - half_fit, int(round(px0)) + half_fit + 1
    x, yy = np.arange(lo, hi, dtype=float), y[lo:hi].astype(float)
    ps, _, _ = labcal._fit(x, yy, noise, labcal.supergauss,
                           [yy.max() - yy.min(), f['mu_px'], f['fwhm_gauss_px'] / labcal.FWHM_PER_SIGMA,
                            yy.min(), 2.0],
                           ([0, lo, 0.5, -np.inf, 1.0], [np.inf, hi, 10, np.inf, 8.0]))
    amp, mu, sig, base, pp = ps
    disp = float(labcal.dpoly(c, mu))
    xp = np.arange(int(round(px0)) - half_plot, int(round(px0)) + half_plot + 1, dtype=float)
    prof = (y[xp.astype(int)] - base) / amp
    fw = labcal.FWHM_PER_SIGMA * sig * disp
    sg = lambda d: srf.srf_kernel(d, fw / srf.FWHM_PER_SIGMA, 'supergauss', pp)  # noqa: E731
    ga = lambda d: srf.srf_kernel(d, fw / srf.FWHM_PER_SIGMA, 'gauss')           # noqa: E731
    far = np.abs(xp - mu) * disp > 4.0
    return dict(dx=(xp - mu) * disp, prof=prof, sg=sg, gauss=ga, fwhm=fw, p=pp,
                floor=noise / amp, fwhm_table=f.get('fwhm_sg_px', np.nan) * disp,
                pedestal=float(np.median(prof[far])))


def fig9():
    """What the SRF looks like: lab lamp-line profiles, linear and logarithmic."""
    cols = ('#257de0', '#00a888', '#c0392b')
    fig, axs = plt.subplots(2, 4, figsize=(16, 7.2), sharex=True)
    xx = np.linspace(-6, 6, 601)
    for j, (sn, ep) in enumerate(FIG9_INST):
        for k, (ch, nm) in enumerate((('E', 'E (irradiance)'), ('L', 'L (radiance)'))):
            top, bot = axs[0, 2 * j + k], axs[1, 2 * j + k]
            for (lam, lab), col in zip(FIG9_LINES, cols):
                r = lab_profile(sn, ep, lam, ch)
                assert abs(r['fwhm'] - r['fwhm_table']) < 0.01, (sn, ch, lam)
                NUMBERS.extend([('fig9', '%s %s %.1f p' % (sn, ch, lam), r['p']),
                                ('fig9', '%s %s %.1f floor' % (sn, ch, lam), r['floor']),
                                ('fig9', '%s %s %.1f pedestal' % (sn, ch, lam), r['pedestal'])])
                for ax in (top, bot):
                    ax.plot(r['dx'], np.where(r['prof'] > 0, r['prof'], np.nan) if ax is bot else r['prof'],
                            ls='', marker='o', ms=4.5, color=col,
                            label=('%s nm: FWHM %.2f nm, p %.1f' % (lab, r['fwhm'], r['p']))
                            if ax is bot else None)
                    ax.plot(xx, r['sg'](xx), color=col, lw=1.4)
                    ax.plot(xx, r['gauss'](xx), color=col, lw=1, ls='--', alpha=0.8)
                bot.axhline(r['floor'], color=col, lw=0.8, ls=':')
            top.set_title('%s, %s' % (sn, nm))
            top.set_ylim(-0.08, 1.12)
            bot.set(yscale='log', ylim=(5e-4, 1.6), xlabel='distance from the line centre (nm)')
            bot.legend(loc='lower center', fontsize=7.2, handlelength=1.0, borderaxespad=0.2,
                       frameon=True, facecolor='white', edgecolor='none', framealpha=0.9)
    axs[0, 0].set_ylabel('lamp line, peak = 1')
    axs[1, 0].set_ylabel('lamp line, peak = 1 (log)')
    hs = [axs[0, 0].plot([], [], color='#555', lw=s_, ls=l_)[0]
          for s_, l_ in ((1.4, '-'), (1.0, '--'), (0.8, ':'))]
    fig.legend(hs, ['fitted super-Gaussian (p = 2: Gaussian; p > 2: flat-topped)',
                    'Gaussian of the same FWHM', 'noise level of the line'],
               loc='lower center', ncol=3, fontsize=9)
    for ax in axs.ravel():
        ax.set_xlim(-5.5, 5.5)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    path = os.path.join(FIGS, 'fig9_lab_srf.png')
    fig.savefig(path, dpi=150)
    plt.close(fig)
    print('wrote', os.path.relpath(path, REPO))


def main():
    os.makedirs(FIGS, exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig7, fig8, fig9, figA1):
        f()
    pd.DataFrame(NUMBERS, columns=['figure', 'item', 'value']).to_csv(
        os.path.join(WIGGLES_DIR, 'note_figures.csv'), index=False, float_format='%.4g')


if __name__ == '__main__':
    main()
