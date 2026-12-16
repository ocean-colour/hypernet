"""The H1/H2 wiggle budget of every delivered sequence (L1A prompts task 5, refreshed
from Phase 0b task 12).

rho_w is the L2A product as delivered (linear interpolation of E), ``reflectance`` or
``reflectance_nosc`` by site (``whn_explore.product_for``).  rho_w'' is the second
difference on the L grid, as in Phase 0 task 8f; windows are +-5 nm about the line
groups of ``srf.LINES``.

**Part 1, the Phase 0 metrics on L1A, every sequence.**  ``phase0a_budget_veit.budget``
with the empirical line fits of native E and Ld: the measured relative residual, the H1
and H2 predictions and alpha2 (the fraction of the H2 profile present).  Compared line by
line with the Release 2 result of task 8f (``phase0e_*.csv``).

**Part 2, the rho_w'' budget from the template SRFs, `cal` half only.**  The empirical
widths are SRF x line width and read too wide, so the prediction is repeated from the
SRFs themselves: the model irradiance Emod observed with the group's SRFs (equal-weight
medians over the clear `cal` sequences; E with the shape of today's SRF table, L Gaussian).
With E_s = Emod * SRF_s and I the linear interpolation from the E grid to the L grid, the
processor's rho_w is the true one times

    H1 = E_E(L grid) / I[E_E(E grid)]        interpolation
    H2 = E_L(L grid) / E_E(L grid)           SRF mismatch
    H3 = the rest when both grids carry their measured shift + stretch  (wavelength scale)

and each is turned into rho_w'' with the local continuum of ``reflectance_nosc``.  The
product matters: ``reflectance`` = ``reflectance_nosc`` - epsilon, and the error of Ed
multiplies the first, so the wiggle scales with ``nosc`` (rho_w'' itself is the same for
both).  Predicting with the continuum of ``reflectance``, as Phase 0 did, reads too low in
dark water.  ``alpha12_rho2`` projects the measured rho_w'' on that of H1 and H2 together
(1 = the predicted amplitude; on H2 alone a perfect model gives < 1, as H1 partly cancels
H2); ``alpha12_rho2_refl`` is the same from the continuum of ``reflectance``.  ``left_*`` is
rms(measured - predicted) / rms(measured), 1 = explains nothing, 0 = everything.  This is
close to what gate G3 scores, hence never computed here on a `test` sequence; and no
other E shape is tried, because task 8 must not choose it from rho_w.

Outputs: ``$OS_COLOR/hypernet/wiggles/phase0/budget_{lines,rho2}.parquet``; committed
``phase0_budget.csv`` (per sequence), ``phase0_budget_{summary,by_line,pairs,rho2,floor,forecast}.csv``
and ``figs/l1a/budget.png``.

Run from the repository root: ``python -m hypernet.wiggles.phase0b_budget``.
"""
import os

import numpy as np
import pandas as pd

from hypernet import emod, labcal, srf, srfcal  # noqa: E402
from hypernet import whn_l1a as wl  # noqa: E402
from hypernet.whn_explore import product_for  # noqa: E402
from hypernet.wiggles import phase0a_budget_veit as b7  # noqa: E402
from hypernet.wiggles import OUT, WIGGLES_DIR  # noqa: E402

FIG_L1A = os.path.join(WIGGLES_DIR, 'figs', 'l1a')
NARROW_E = ('HYPSTAR_122302', 'HYPSTAR_122304', 'HYPSTAR_120242')
GROUPS = ['CaHK', 'G', 'Hb', 'Mgb', 'NaD', 'Ha']
BLUE = GROUPS[:5]
LABEL = dict(CaHK='Ca H/K', G='G band', Hb='Hβ', Mgb='Mg b', NaD='Na D', Ha='Hα')
PAIRS = [('VEIT 122304 / 122305', 'VEIT', 'HYPSTAR_122304', 'HYPSTAR_122305'),
         ('GAIT 120242 / 121222', 'GAIT', 'HYPSTAR_120242', 'HYPSTAR_121222'),
         ('MAFR 121231 / 122303 (both E ~ L)', 'MAFR', 'HYPSTAR_121231', 'HYPSTAR_122303')]
KEYS = ['row', 'site_code', 'sequence_time', 'system_id', 'cal_period', 'split', 'in_table',
        'water_type', 'sza_l1a', 'sky']
GROUP = ['system_id', 'cal_period']


def rho2_baseline(wave, rho, lo=400.0, hi=700.0, width=10.0):
    """25th percentile over 10 nm tiles of rms(rho_w'') -- the quiet level."""
    d2 = np.gradient(np.gradient(rho, wave), wave)
    vals = []
    for a in np.arange(lo, hi, width):
        m = (wave >= a) & (wave < a + width) & np.isfinite(d2)
        if m.sum() > 3:
            vals.append(np.sqrt(np.mean(d2[m] ** 2)))
    return float(np.percentile(vals, 25)) if vals else np.nan


def d2(y, x):
    return np.gradient(np.gradient(y, x), x)


def group_srfs():
    """Per instrument x cal period: the E and L SRF and the E and L wavelength scale,
    from the clear `cal` sequences."""
    from hypernet.wiggles.l1a_vs_l2_fwhm import model
    t = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    sc = pd.read_parquet(os.path.join(OUT, 'scale_fits.parquet'))
    t = t[t['ok'].astype(bool) & t['in_table'].astype(bool)]
    sc = sc[sc['in_table'].astype(bool)]
    out = {}
    for k, g in t.groupby(GROUP):
        sh = labcal.srf_shape_for(k[0], 'E', k[1].split('/')[-1])
        sg = sh['shape'] == 'supergauss'
        s = sc[(sc['system_id'] == k[0]) & (sc['cal_period'] == k[1])]
        s = s.groupby('channel')[['shift', 'stretch']].median()
        out[k] = dict(
            E=model(g[(g['channel'] == 'E') & (g['fit'] == ('sg_lab' if sg else 'gauss'))],
                    'E', sh['shape_p'] if sg else None, equal=True),
            L=model(g[(g['channel'] == 'Ld') & (g['fit'] == 'gauss')], 'Ld', equal=True),
            scale_E=dict(s.loc['E']), scale_L=dict(s.loc['Ld']))
    return out


def factors(em, gE, gL, m):
    """H1, H2 and H3 on the L grid (see the module docstring)."""
    obs = lambda grid, s: srf.convolve_to_grid(em['lam'], em['E'], grid, s)  # noqa: E731
    EL_E, EL_L = obs(gL, m['E']), obs(gL, m['L'])
    h1 = EL_E / np.interp(gL, gE, obs(gE, m['E']))
    h2 = EL_L / EL_E
    cE, cL = (srfcal.correct_wavelengths(g, s) for g, s in
              ((gE, m['scale_E']), (gL, m['scale_L'])))
    full = obs(cL, m['L']) / np.interp(gL, gE, obs(cE, m['E']))
    return h1, h2, full / (h1 * h2)


def rho2_budget(rho, w, h, base, refl=None):
    """``rho`` is reflectance_nosc; ``refl`` the SimSpec-corrected one.  Per solar line group: measured and predicted rms rho_w'' and what is left."""
    h1, h2, h3 = h
    meas = d2(rho, w)
    rows = []
    for grp in GROUPS:
        g = srf.LINES[srf.LINES['group'] == grp]
        lo, hi = g['lam_air'].min() - b7.HALF, g['lam_air'].max() + b7.HALF
        res, m = b7._residual(w, rho, lo, hi)
        cont = rho / (1 + res)
        pred = {k: d2(cont * v, w) for k, v in (
            ('H1', h1), ('H2', h2), ('H3', h3), ('H12', h1 * h2), ('H123', h1 * h2 * h3))}
        rm = b7._rms(meas, m)
        r = dict(group=grp, rms_meas=rm, baseline=base,
                 excess=np.sqrt(max(rm ** 2 - base ** 2, 0.)))
        r.update({'rms_' + k: b7._rms(v, m) for k, v in pred.items()})
        r.update({'rem_' + k: b7._rms(meas - v, m) for k, v in pred.items()})
        r.update({'left_' + k: b7._rms(meas - v, m) / rm for k, v in pred.items()})
        f = m & np.isfinite(meas) & np.isfinite(pred['H12'])
        r['alpha12_rho2'] = float(np.sum(meas[f] * pred['H12'][f]) /
                                  np.sum(pred['H12'][f] ** 2))
        if refl is not None:
            c2 = refl / (1 + b7._residual(w, refl, lo, hi)[0])
            p2 = d2(c2 * h1 * h2, w)
            r['alpha12_rho2_refl'] = float(np.sum(meas[f] * p2[f]) / np.sum(p2[f] ** 2))
            r['cont_ratio'] = float(np.nanmedian(refl[m]) / np.nanmedian(rho[m]))
        r['corr_H12'] = float(np.corrcoef(meas[f], pred['H12'][f])[0, 1])
        rows.append(r)
    return pd.DataFrame(rows)


def run(index, line_fits):
    ok = index['status'].isin(['delivered', 'extra']) & index['L1A_IRR'].notna() & \
        index['L1A_RAD'].notna() & index['L2A_REF'].notna()
    srfs = group_srfs()
    lines, rho2 = [], []
    fits = {k: g for k, g in line_fits.groupby(['site_code', 'sequence_time'])}
    for i, r in index[ok].reset_index(drop=True).iterrows():
        keys = {k: r.get(k) for k in KEYS}
        try:
            f = fits[r['site_code'], r['sequence_time']]
            irr, rad = wl.load_l1a_irr(r['L1A_IRR']), wl.load_l1a_rad(r['L1A_RAD'])
            l2a = wl.load_l2a(r['L2A_REF'])
            var, std = product_for(r['site_code'] + '_H')
            refl, nosc = l2a['reflectance'][:, 0], l2a['reflectance_nosc'][:, 0]
            l2a['reflectance'], l2a['std_reflectance'] = l2a[var], l2a[std]
            df = b7.budget(irr, rad, l2a, f[f['channel'] == 'E'].reset_index(drop=True),
                           f[f['channel'] == 'Ld'].reset_index(drop=True))
            rho, w = l2a['reflectance'][:, 0], l2a['wave']
            base = rho2_baseline(w, rho)
            df = df.assign(rho2_baseline=base, rho2_excess=df['rms_rho2'] / base,
                           product=var, **keys)
            lines.append(df)
            if r['split'] == 'cal':
                m = srfs[r['system_id'], r['cal_period']]
                h = factors(emod.emod_for(r['sza_l1a']), irr['wave'], w, m)
                rho2.append(rho2_budget(nosc, w, h, base, refl).assign(**keys))
        except Exception as ex:
            print('%s %s: %s: %s' % (r['site_code'], r['sequence_time'], type(ex).__name__, ex))
        if (i + 1) % 50 == 0:
            print('%d/%d' % (i + 1, ok.sum()), flush=True)
    add = lambda t: t.assign(cls=np.where(t['system_id'].isin(NARROW_E),  # noqa: E731
                                          'narrow-E', 'E ~ L'))
    return add(pd.concat(lines, ignore_index=True)), add(pd.concat(rho2, ignore_index=True))


def per_sequence(lines):
    """Medians over Ca H/K to Na D (the "blue" lines of task 8f)."""
    b = lines[lines['group'].isin(BLUE)]
    s = b.groupby(KEYS + ['cls', 'product'], dropna=False).agg(
        n_fit=('fit_ok', 'sum'), rms_rho_rel=('rms_rho_rel', 'median'),
        rms_H1=('rms_H1', 'median'), rms_H2=('rms_H2', 'median'),
        rho2_excess=('rho2_excess', 'median'), rho2_baseline=('rho2_baseline', 'first'),
        alpha2_LdEd=('alpha2_LdEd', 'median'), alpha2_LuEd=('alpha2_LuEd', 'median'),
        alpha2_rho=('alpha2_rho', 'median')).reset_index()
    return s


def summarise(s):
    cols = ['rms_rho_rel', 'rms_H1', 'rms_H2', 'rho2_excess', 'alpha2_LdEd', 'alpha2_LuEd',
            'alpha2_rho']
    rows = []
    for by in ('cls', 'system_id', 'water_type', 'sky', 'split'):
        for k, g in s.groupby(by):
            r = dict(group_by=by, group=k, n=len(g))
            for c in cols:
                r[c], r[c + '_iqr'] = g[c].median(), g[c].quantile(.75) - g[c].quantile(.25)
            rows.append(r)
    return pd.DataFrame(rows)


def by_line(lines):
    """Class medians per line, against the Release 2 ones of task 8f."""
    x = lines[lines['group'].isin(GROUPS) & lines['split'].isin(['cal', 'test'])]
    t = x.groupby(['group', 'cls'])[['rms_rho_rel', 'rms_H1', 'rms_H2']].median().unstack()
    n, e = (t.xs(c, axis=1, level=1) for c in ('narrow-E', 'E ~ L'))
    out = pd.DataFrame(dict(rms_EL=e['rms_rho_rel'], rms_narrow=n['rms_rho_rel'],
                            ratio=n['rms_rho_rel'] / e['rms_rho_rel'], H1_EL=e['rms_H1'],
                            H1_narrow=n['rms_H1'], H2_EL=e['rms_H2'], H2_narrow=n['rms_H2']))
    out['excess_narrow'] = np.sqrt(np.clip(out['rms_narrow'] ** 2 - out['rms_EL'] ** 2, 0, None))
    old = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase0e_lines_by_class.csv'), index_col=0)
    for a, b in (('rms_EL', 'rms_E~L'), ('rms_narrow', 'rms_narrowE'), ('ratio', 'ratio'),
                 ('H2_narrow', 'H2_narrowE'), ('excess_narrow', 'excess_narrowE')):
        out[a + '_L2'] = old[b]
    return out.loc[GROUPS].reset_index()


def same_site(lines, nboot=1000):
    rng, rows = np.random.default_rng(1), []
    old = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase0e_pairs_by_line.csv'))
    for name, site, a, b in PAIRS:
        o = old[old['pair'].str.startswith(site)].set_index('group')['ratio']
        for grp in GROUPS:
            x = lines[(lines['site_code'] == site) & (lines['group'] == grp) &
                      lines['split'].isin(['cal', 'test'])]
            u, v = (x.loc[x['system_id'] == s, 'rms_rho_rel'].dropna().values for s in (a, b))
            bs = [np.median(rng.choice(u, len(u))) / np.median(rng.choice(v, len(v)))
                  for _ in range(nboot)]
            lo, hi = np.percentile(bs, [16, 84])
            rows.append(dict(pair=name, group=grp, n_a=len(u), n_b=len(v),
                             ratio=np.median(u) / np.median(v), lo68=lo, hi68=hi,
                             ratio_L2=o[grp]))
    return pd.DataFrame(rows)


def rho2_summary(t):
    """Medians of the rho_w'' budget per line: class, instrument, class x water type."""
    cols = ['rms_meas', 'baseline', 'excess', 'rms_H1', 'rms_H2', 'rms_H3', 'rms_H12',
            'rms_H123', 'left_H1', 'left_H2', 'left_H12', 'left_H123', 'alpha12_rho2', 'alpha12_rho2_refl',
            'cont_ratio', 'corr_H12', 'rem_H12', 'rem_H123']
    out = []
    for by in (['cls'], ['system_id'], ['cls', 'water_type']):
        g = t.groupby(by + ['group'])
        x = g[cols].median().assign(n=g.size()).reset_index()
        x.insert(0, 'name', x[by].agg(', '.join, axis=1))
        out.append(x.drop(columns=by).assign(by=' x '.join(by)))
    out = pd.concat(out, ignore_index=True)
    out['group'] = pd.Categorical(out['group'], GROUPS)
    return out.sort_values(['by', 'name', 'group']).reset_index(drop=True)


def forecast(t):
    """What subtracting the predicted H1 + H2 does to the five lines G band to H alpha
    taken together, per sequence (`cal` half).  A forecast for gate G3, not its score: the
    ``srf`` method itself is not run here.  ``excess``: rms over the quiet level, in
    quadrature."""
    rows = []
    for (inst, st, ts), g in t[t['group'] != 'CaHK'].groupby(['system_id', 'site_code',
                                                              'sequence_time']):
        m, q = np.sqrt(np.mean(g['rms_meas'] ** 2)), np.sqrt(np.mean(g['rem_H12'] ** 2))
        b = g['baseline'].iloc[0]
        ex = [np.sqrt(max(v ** 2 - b ** 2, 0)) for v in (m, q)]
        rows.append(dict(system_id=inst, red_rms=1 - q / m,
                         red_excess=1 - ex[1] / ex[0] if ex[0] > 0 else np.nan))
    d = pd.DataFrame(rows)
    return d.groupby('system_id').agg(
        n=('red_rms', 'size'), red_rms=('red_rms', 'median'),
        red_excess=('red_excess', 'median'), red_excess_q25=('red_excess', lambda v: v.quantile(.25)),
        red_excess_q75=('red_excess', lambda v: v.quantile(.75)),
        frac_improve=('red_rms', lambda v: (v > 0).mean())).reset_index()


def floor_pairs(t):
    """Same site: rho_w'' left on the narrow-E instrument once H1 + H2 are subtracted,
    against everything measured on the E ~ L one."""
    rows = []
    for name, site, a, b in PAIRS[:2]:
        for grp in GROUPS:
            x = t[(t['site_code'] == site) & (t['group'] == grp)]
            u, v = x[x['system_id'] == a], x[x['system_id'] == b]
            rows.append(dict(pair=name, group=grp, narrow_meas=u['rms_meas'].median(),
                             narrow_left=u['rem_H12'].median(), EL_meas=v['rms_meas'].median()))
    out = pd.DataFrame(rows)
    return out.assign(ratio_meas=out['narrow_meas'] / out['EL_meas'],
                      ratio_left=out['narrow_left'] / out['EL_meas'])


def same_as_release2(index):
    """Largest difference between the delivered L2A and the Release 2 L2B rho_w."""
    out = []
    for _, r in index[index['status'] == 'delivered'].iterrows():
        a = wl.load_l2a(r['L2A_REF'])
        b = wl.load_l2b(wl.release2_path(r['site'], r['sequence_time'], r['file']))
        out.append(max(float(np.nanmax(np.abs(a[v] - b[v])))
                       for v in ('reflectance', 'reflectance_nosc', 'wave')))
    return np.array(out)


def figure(t, path):
    """Measured and predicted rho_w'' per line and class; what is left."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ser = [('rms_meas', 'measured', '#333333', 'o'), ('baseline', 'quiet level', '#999999', '_'),
           ('rms_H2', 'H2 (SRF mismatch)', '#eb6834', 's'),
           ('rms_H1', 'H1 (interpolation)', '#2a78d6', '^'),
           ('rms_H3', 'H3 (wavelength scale)', '#1baf7a', 'D')]
    fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True, sharey='row')
    x = np.arange(len(GROUPS))
    for ax, bx, cls in zip(axs[0], axs[1], ('narrow-E', 'E ~ L')):
        g = t[t['cls'] == cls].groupby('group')
        q = g[[s[0] for s in ser]].median().loc[GROUPS]
        for j, (c, lab, col, mk) in enumerate(ser):
            ax.plot(x + 0.1 * (j - 2), q[c], ls='', marker=mk, ms=7 if mk != '_' else 14,
                    mew=2 if mk == '_' else 1, color=col, label=lab)
        ax.set_yscale('log')
        n = t.loc[t['cls'] == cls, ['site_code', 'sequence_time']].drop_duplicates().shape[0]
        ax.set_title('%s instruments, %d cal sequences' % (cls.replace('~', '≈'), n),
                     fontsize=10, loc='left')
        for j, (c, lab, col, mk) in enumerate((
                ('left_H1', 'H1 removed', '#2a78d6', '^'), ('left_H12', 'H1 + H2 removed', '#eb6834', 's'),
                ('left_H123', 'H1 + H2 + H3 removed', '#1baf7a', 'D'))):
            m, lo, hi = (g[c].quantile(z).loc[GROUPS] for z in (.5, .25, .75))
            bx.errorbar(x + 0.15 * (j - 1), m, [m - lo, hi - m], ls='', marker=mk, ms=7,
                        color=col, label=lab)
        bx.axhline(1, color='#888', lw=0.8)
        bx.set_xticks(x, [LABEL[k] for k in GROUPS])
    axs[0, 0].set_ylabel("rms ρw'' within ±5 nm (nm⁻²), median")
    axs[1, 0].set_ylabel("rms(ρw'' − predicted) / rms ρw''\nmedian and quartiles")
    axs[1, 0].set_ylim(0, None)
    axs[0, 1].legend(fontsize=8, frameon=False)
    axs[1, 0].legend(fontsize=8, frameon=False, loc='lower right')
    for a in axs.ravel():
        a.grid(alpha=0.25, lw=0.6)
        a.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    pd.set_option('display.width', 230, 'display.max_columns', 40, 'display.max_rows', 200)
    lines, rho2 = run(pd.read_parquet(os.path.join(OUT, 'request_index.parquet')),
                      pd.read_parquet(os.path.join(OUT, 'line_fits.parquet')))
    lines.to_parquet(os.path.join(OUT, 'budget_lines.parquet'))
    rho2.to_parquet(os.path.join(OUT, 'budget_rho2.parquet'))
    s = per_sequence(lines)
    summ, bl, pr, r2 = summarise(s), by_line(lines), same_site(lines), rho2_summary(rho2)
    fl, fc = floor_pairs(rho2), forecast(rho2)
    for name, d in (('', s), ('_summary', summ), ('_by_line', bl), ('_pairs', pr),
                    ('_rho2', r2), ('_floor', fl), ('_forecast', fc)):
        d.to_csv(os.path.join(WIGGLES_DIR, 'phase0_budget%s.csv' % name), index=False,
                 float_format='%.4g')
    os.makedirs(FIG_L1A, exist_ok=True)
    figure(rho2, os.path.join(FIG_L1A, 'budget.png'))
    show = lambda d, f='%.4f': print(d.to_string(index=False, float_format=f))  # noqa: E731
    print('%d sequences; rho_w\'\' budget on %d cal' % (len(s), len(rho2) // len(GROUPS)))
    show(summ[[c for c in summ if not c.endswith('iqr')]])
    dif = same_as_release2(pd.read_parquet(os.path.join(OUT, 'request_index.parquet')))
    print('\ndelivered L2A against Release 2 L2B: %d of %d sequences identical, largest '
          'difference %.1e' % ((dif == 0).sum(), len(dif), dif.max()))
    print('\nby line and class (_L2: task 8f)')
    show(bl)
    print('\nsame-site pairs')
    show(pr, '%.2f')
    print("\nrho_w'' budget, cal half")
    show(r2[['name', 'group', 'n'] + [c for c in r2 if c.startswith(
        ('rms', 'base', 'left', 'alpha', 'cont', 'corr', 'rem'))]], '%.3g')
    print('\nsame site, cal half: what is left on narrow-E against all of E ~ L')
    show(fl, '%.3g')
    print('\nG band to H alpha together, cal half: reduction if the predicted H1 + H2 is removed')
    show(fc, '%.2f')


if __name__ == '__main__':
    main()
