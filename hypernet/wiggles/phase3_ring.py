"""Phase 3, the Ring check (L1A prompts, task 15): is there sky line-filling in the residual?

Rotational Raman scattering in the air (the Ring effect) fills solar lines in skylight more
than in the total irradiance.  If reflected skylight leaves some of that in rho_w, the residual
at a line should grow with the share of reflected sky in Lu, x = rho_f Ld / Lu.

**The residual at a line** is the filling-in ``a`` of rho_w (``srf``, L2A average): within 5 nm
of the line, rho_w / mean = quadratic + a D, where D is the depth 1 - M / max(M) of the model
irradiance M through the L SRF at the corrected L wavelengths.  a > 0: rho_w peaks at the line;
a = 0.01: 1 % of the line is filled in.  ``aj`` is the same with D' and D'' in the fit, which
take up what is left of a wavelength or width error.  ``a_sky`` is the filling-in of Ld / Ed.

**The regression**, per line over sequences: a = c(instrument, calibration period) + s x +
g ``ld_ed_750``.  The constants take up SRF errors, which belong to the instrument.  Errors
are HC3, p-values one-sided for s > 0 and Holm-corrected over the six lines.  Variants:

- ``joint``: ``aj``;
- ``on_lu``: the filling-in relative to Lu, a (1 - x);
- ``site``: one constant per site as well; ``test``: the hold-out half only; ``linear``: the
  uncorrected product, for comparison; ``log_sky``: log of the covariate; ``rank``: the partial
  rank correlation.

**Telling the sky from a constant share of Ed** (added after the first run showed positive
slopes).  Raman scattering in the *water*, or stray light in L, also fills lines.  Such a term
is a share of Ed that does not follow the reflected sky, but it weighs most where rho_w is
small, which is where x is large.  Two regressions separate them:

- ``with_inverse``: ``main`` plus a term r / rho_w, which is what a constant share gives
  (``share`` = r, in units of rho_w);
- ``absolute``: a rho_w = c + s rho_sky + g ``ld_ed_750``, rho_sky = pi rho_f Ld / Ed.  Here s
  is the filling-in left per unit of reflected sky, and a constant share goes into c.

**The size the Ring effect can have.**  Reflected sky can leave at most its own filling-in: s
cannot exceed ``a_sky``, even if none of it had been subtracted.  ``phase3_ring_sky.csv`` gives
``a_sky`` per line and sky class with bootstrap intervals, on the E ~ L instruments, where no
SRF mismatch enters.

Outputs: ``hypernet/wiggles/phase3_ring.csv`` (the regressions), ``phase3_ring_levels.csv``
(median filling-in per instrument and line), ``figs/phase3/ring.png``; per sequence and line
``$OS_COLOR/hypernet/wiggles/phase3/ring.parquet``.  Run from the repository root:
``python -m hypernet.wiggles.phase3_ring [--workers 12] [--summary]``.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from hypernet import edinterp, emod, srftable  # noqa: E402
from hypernet import wiggle_metrics as wm  # noqa: E402
from hypernet.srfcal import HALF, LAM0  # noqa: E402
from hypernet.wiggles import WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase3_metrics import FIG3, KEEP, NARROW_E  # noqa: E402
from hypernet.wiggles.phase3_recompute import MANIFEST, PHASE3, TABLE_CAL  # noqa: E402

RING = os.path.join(PHASE3, 'ring.parquet')
LINES = {'Ca H/K': ('Ca K', 'Ca H'), **{n: (n,) for n in wm.SOLAR5}}


def filling(wave, y, model, names, joint=False):
    """(a, its standard error): the filling-in of ``y`` at the lines ``names``."""
    m = wm.line_mask(wave, names)
    w = wave[m]
    M = model[m] / model[m].max()
    t = (w - w.mean()) / wm.HALF
    cols = [1 - M, np.ones(w.size), t, t ** 2]
    if joint:
        g = np.gradient(model, wave)
        cols += [c[m] / np.abs(c[m]).max() for c in (g, np.gradient(g, wave))]
    A = np.column_stack(cols)
    v = y[m] / y[m].mean()
    c, *_ = np.linalg.lstsq(A, v, rcond=None)
    s2 = np.sum((v - A @ c) ** 2) / (w.size - A.shape[1])
    return float(c[0]), float(np.sqrt(s2 * np.linalg.inv(A.T @ A)[0, 0]))


def one(r):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'nosc_srf', 'nosc_linear', 'ed_srf',
                                            'ld', 'lu', 'rhof'])
    d = d[(d['scan'] == -1) & d['wave'].between(386.0, 700.0)]
    w = d['wave'].values
    table = srftable.load_srf_table(TABLE_CAL)
    lam = w + r['shift_Ld'] + r['stretch_Ld'] * (w - LAM0) / HALF
    mod = edinterp.model_on_grid(emod.emod_for(r['sza_l1a']), lam,
                                 srftable.srf_for(r['system_id'], 'Ld', r['sequence_time'], table))
    v = {c: d[c].values.astype(float) for c in d.columns if c not in ('scan', 'wave')}
    rows = []
    for n, names in LINES.items():
        m = wm.line_mask(w, names)
        a, ea = filling(w, v['nosc_srf'], mod, names)
        aj, eaj = filling(w, v['nosc_srf'], mod, names, joint=True)
        rows.append(dict({k: r[k] for k in KEEP}, line=n, a=a, a_err=ea, aj=aj, aj_err=eaj,
                         a_linear=filling(w, v['nosc_linear'], mod, names)[0],
                         a_sky=filling(w, v['ld'] / v['ed_srf'], mod, names)[0],
                         x=float(np.mean(v['rhof'][m] * v['ld'][m]) / np.mean(v['lu'][m])),
                         rho=float(np.mean(v['nosc_srf'][m]))))
    return rows


def ols(y, X):
    """(coefficients, HC3 standard errors, degrees of freedom)."""
    P = np.linalg.pinv(X.T @ X)
    b = P @ X.T @ y
    e = (y - X @ b) / (1 - np.einsum('ij,jk,ik->i', X, P, X))
    return b, np.sqrt(np.diag(P @ ((X * (e ** 2)[:, None]).T @ X) @ P)), \
        len(y) - np.linalg.matrix_rank(X)


def regress(g, y='a', by=('system_id', 'cal_period'), log=False, x='x', inverse=False):
    """y = constants + s x + g ld_ed_750: dict for s and g."""
    z = g['ld_ed_750'].values.astype(float)
    z = np.log10(z) if log else z
    D = pd.get_dummies(g[list(by)].astype(str).agg('|'.join, axis=1)).values.astype(float)
    gx = g[x].values
    X = np.column_stack([gx, z] + ([1.0 / g['rho'].values] if inverse else []) + [D])
    v = g[y].values
    b, se, dof = ols(v, X)
    q = D @ np.linalg.pinv(D)                      # within-group ranks, for a partial correlation
    ra, rx, rz = (stats.rankdata(u - q @ u) for u in (v, gx, z))
    c = np.corrcoef([ra, rx, rz])
    pr = (c[0, 1] - c[0, 2] * c[1, 2]) / np.sqrt((1 - c[0, 2] ** 2) * (1 - c[1, 2] ** 2))
    within = gx - q @ gx
    return dict(n=len(g), slope=b[0], slope_err=se[0], t=b[0] / se[0],
                p=float(stats.t.sf(b[0] / se[0], dof)),
                share=b[2] if inverse else np.nan, share_err=se[2] if inverse else np.nan, sky_slope=b[1], sky_err=se[1],
                partial_rank=pr, sd_x=float(within.std()), corr_x_sky=float(
                    np.corrcoef(within, z - q @ z)[0, 1]))


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty(p.size)
    adj[o] = np.minimum(np.maximum.accumulate(p[o] * (p.size - np.arange(p.size))), 1.0)
    return adj


def regressions(df):
    df = df.assign(a_lu=df['a'] * (1 - df['x']), a_abs=df['a'] * df['rho'],
                   rho_sky=df['rho'] * df['x'] / (1 - df['x']))
    nar = df['system_id'].isin(NARROW_E)
    sets = {'main': (df, {}), 'joint': (df, dict(y='aj')), 'on_lu': (df, dict(y='a_lu')),
            'with_inverse': (df, dict(inverse=True)),
            'absolute': (df, dict(y='a_abs', x='rho_sky')),
            'absolute_test': (df[df['split'] == 'test'], dict(y='a_abs', x='rho_sky')),
            'absolute_clear': (df[df['sky'] == 'clear'], dict(y='a_abs', x='rho_sky')),
            'site': (df, dict(by=('system_id', 'cal_period', 'site_code'))),
            'test': (df[df['split'] == 'test'], {}), 'linear': (df, dict(y='a_linear')),
            'log_sky': (df, dict(log=True)), 'narrow_E': (df[nar], {}),
            'E_like_L': (df[~nar], {})}
    sets.update({k[-6:]: (g, {}) for k, g in df.groupby('system_id')})
    rows = []
    for name, (g, kw) in sets.items():
        rr = [dict(variant=name, line=n, **regress(g[g['line'] == n], **kw)) for n in LINES]
        for r, p in zip(rr, holm([r['p'] for r in rr])):
            rows.append(dict(r, p_holm=p))
    return pd.DataFrame(rows)


def sky_filling(df, n_boot=2000, seed=3):
    """Median filling-in of Ld / Ed per line, E ~ L instruments, with 95 % intervals."""
    rng = np.random.default_rng(seed)
    q = df[~df['system_id'].isin(NARROW_E)]
    rows = []
    for n in LINES:
        for c in ('all', 'clear', 'not clear'):
            g = q[(q['line'] == n) & ((c == 'all') | ((q['sky'] == 'clear') == (c == 'clear')))]
            v = g['a_sky'].values
            b = np.median(v[rng.integers(0, v.size, (n_boot, v.size))], axis=1)
            rows.append(dict(line=n, sky=c, n=v.size, a_sky=np.median(v),
                             lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5)))
    return pd.DataFrame(rows)


def figure(df, reg, sf, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    cols = dict(zip(sorted(df['system_id'].unique()), (
        '#eb6834', '#2a78d6', '#7a5cc7', '#eda100', '#8a8a8a', '#1baf7a', '#e87ba4')))
    fig, axs = plt.subplots(2, 3, figsize=(16, 8.6))
    r = reg[reg['variant'] == 'main'].set_index('line')
    ab = reg[reg['variant'] == 'absolute'].set_index('line')
    sky = sf[sf['sky'] == 'all'].set_index('line')['a_sky']
    for ax, n in zip(axs.flat, LINES):
        g = df[df['line'] == n]
        for s, c in cols.items():
            q = g[g['system_id'] == s]
            ax.plot(100 * q['x'], 100 * q['a'], ls='', marker='o', ms=4, alpha=0.6, color=c,
                    label='%s (%s)' % (s[-6:], ', '.join(sorted(q['site_code'].unique()))))
        lo, hi = np.percentile(100 * g['a'], [1, 99])
        ax.set_ylim(lo - 0.4 * (hi - lo), hi + 0.4 * (hi - lo))
        ax.axhline(0, color='#444', lw=0.8)
        ax.set_title('%s: slope %.2f ± %.2f, p(Holm) %.2g\nper unit of reflected sky %.2f ± %.2f; '
                     'filling-in of the sky itself %.3f' % (
                         n, r.loc[n, 'slope'], r.loc[n, 'slope_err'], r.loc[n, 'p_holm'],
                         ab.loc[n, 'slope'], ab.loc[n, 'slope_err'], sky[n]), fontsize=9.5,
                     loc='left')
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    for ax in axs[1]:
        ax.set_xlabel('reflected sky, ρf Ld / Lu (%)')
    for ax in axs[:, 0]:
        ax.set_ylabel('filling-in of ρw at the line, srf (%)')
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, fontsize=8.5, frameon=False, ncol=7, loc='lower center')
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(description='is there sky line-filling in the srf residual?')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--summary', action='store_true', help='from the existing fits')
    a = ap.parse_args(argv)
    if a.summary:
        df = pd.read_parquet(RING)
    else:
        m = pd.read_parquet(MANIFEST)
        m = m[m['reproduced']]
        with get_context('spawn').Pool(a.workers) as pool:
            df = pd.DataFrame([r for x in pool.map(one, m.to_dict('records')) for r in x])
        df.to_parquet(RING, index=False)
    reg = regressions(df)
    reg.to_csv(os.path.join(WIGGLES_DIR, 'phase3_ring.csv'), index=False, float_format='%.4g')
    lev = df.groupby(['system_id', 'line'])[['a', 'aj', 'a_linear', 'a_err', 'a_sky', 'x',
                                             'rho']].median().reset_index()
    lev['n'] = df.groupby(['system_id', 'line']).size().values
    lev.to_csv(os.path.join(WIGGLES_DIR, 'phase3_ring_levels.csv'), index=False,
               float_format='%.4g')
    sf = sky_filling(df)
    sf.to_csv(os.path.join(WIGGLES_DIR, 'phase3_ring_sky.csv'), index=False, float_format='%.4g')
    figure(df, reg, sf, os.path.join(FIG3, 'ring.png'))
    pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.max_rows', 200)
    f3 = (lambda x: '%.3g' % x)
    print(reg.to_string(index=False, float_format=f3))
    print('\n', sf.to_string(index=False, float_format=f3))
    for c in ('a', 'aj', 'a_linear', 'a_err', 'a_sky', 'x'):
        print('\nmedian %s (%%)' % c)
        print((100 * lev.pivot_table(index='system_id', columns='line', values=c))[
            list(LINES)].round(2).to_string())
    return df


if __name__ == '__main__':
    main()
