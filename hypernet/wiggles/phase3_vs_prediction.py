"""Phase 3, measured against predicted (L1A prompts, task 17).

**The comparison the gate uses** (``phase3_vs_prediction.csv``).  Per instrument: the median
reduction of the rho_w'' excess with ``srf`` and ``ruddick2023`` (``phase3_metrics``), for the
five solar lines together, Ca H/K and each line, against the Phase 1 twin at the instrument's
dFWHM (``phase3_prediction``: ``realistic``, which the limits use, and ``noise``).  122304 has
two calibration periods; each sequence is compared with its own period's prediction and limit.
For the ``test`` half, the ``cal`` half (in-sample), and ``test_apart``: ``test`` without the
sequences that share a day and request row with a ``cal`` one.

**With the instrument's own SRFs** (``phase3_vs_prediction_shape.csv``).  The twin with the
table's E (super-Gaussian) and L, ``realistic``: what the correction should reach if the table's
shape is right (``table``); if E is really Gaussian (``truth_gauss``, told the table's shape);
and if the shape had been ignored (``told_gauss``).  Gaussians have the Gaussian-equivalent
width.  This puts the super-Gaussian rows of ``phase2_shape_check.csv`` on the gate's metric.

**The floor** (``phase3_vs_prediction_floor.csv``).  The twin's true rho_w has little line
structure.  In the data the E ~ L instruments show some that no method removes.  At a shared
site, the excess per unit of rho_w of the E ~ L instrument gives the most a correction of the
other can reach: 1 - floor / linear.

**Is the remainder common?**  Per instrument, the median over sequences of rho_w'' / rho_w
per pixel (a stack) near the lines; correlations between the stacks of different instruments.

**The window pattern** (``phase3_vs_prediction_windows.csv``): the rms of rho_w'' / rho_w in the
10 nm windows of the wavelength-scale pattern, without line pixels, relative to the running
median of five windows: are the windows with a large pattern (``MARKED``) rougher?

The floor, the stacks and the shape twin explain a result already seen (tasks 13-16); they are
not tests fixed beforehand.

Outputs also: ``figs/phase3/vs_prediction.png``, and, outside the repository because they show
delivered spectra, ``$OS_COLOR/hypernet/wiggles/phase3/figs_spectra/*.png``.  Run from the
repository root: ``python -m hypernet.wiggles.phase3_vs_prediction [--workers 12]``.
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

from hypernet import srf, srfcal, srftable, twin
from hypernet import wiggle_metrics as wm
from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.phase1_prediction import retrievals
from hypernet.wiggles.phase3_metrics import FIG3, METRICS, NARROW_E, key
from hypernet.wiggles.phase3_prediction import GATE, PREDICTION, at_dfwhm, line_sets
from hypernet.wiggles.phase3_recompute import MANIFEST, PATTERN_CAL, PHASE3, TABLE_CAL

SPECTRA = os.path.join(PHASE3, 'figs_spectra')
MARKED = (415.0, 505.0, 565.0, 605.0, 665.0)
SETS = ('solar', 'cahk') + wm.SOLAR5
MIN_DEFINED = 3
#: narrow-E instrument: the E ~ L one at the same site
PARTNER = {'HYPSTAR_122304': 'HYPSTAR_122305', 'HYPSTAR_120242': 'HYPSTAR_121222'}
EXAMPLES = {'clear': ('HYPSTAR_122304', 'VEIT', 'srf'), 'dark': ('HYPSTAR_122302', 'THFR', 'srf'),
            'turbid': ('HYPSTAR_121231', 'MAFR', 'linear_scaled')}


def boot(v, fn=np.median, n=2000, seed=6):
    v = np.asarray(v, float)
    rng = np.random.default_rng(seed)
    return np.percentile(fn(v[rng.integers(0, v.size, (n, v.size))], axis=1), [2.5, 97.5])


def halves(m):
    """{name: rows of ``m``} for test, test_apart and cal."""
    day = m['sequence_time'].str[:8]
    cal = set(zip(m['row'][m['split'] == 'cal'], day[m['split'] == 'cal']))
    shared = pd.Series([k in cal for k in zip(m['row'], day)], index=m.index)
    t = m['split'] == 'test'
    return {'test': m[t], 'test_apart': m[t & ~shared], 'cal': m[m['split'] == 'cal']}


def compare(m, pred, gate):
    g = gate.set_index(['system_id', 'cal_period'])
    rows = []
    for half, q in halves(m).items():
        for i, gi in q.groupby('system_id'):
            lin = gi[gi['method'] == 'linear'].set_index(['site_code', 'sequence_time'])
            per = lin['cal_period']
            for meth in ('ruddick2023', 'srf'):
                x = gi[gi['method'] == meth].set_index(['site_code', 'sequence_time'])
                for n in SETS:
                    c = 'excess_' + key(n)
                    ok = lin[c] > 0
                    red = (1 - x[c] / lin[c])[ok]
                    p = {sc: np.mean([at_dfwhm(pred, g.loc[(i, k), 'delta_fwhm'], sc, meth, n,
                                               'reduction') for k in per])
                         for sc in ('realistic', 'noise')}
                    r = dict(half=half, system_id=i, method=meth, line=n, n=len(lin),
                             n_defined=int(ok.sum()), predicted=p['realistic'],
                             predicted_noise=p['noise'])
                    if ok.sum() >= MIN_DEFINED:
                        lo, hi = boot(red)
                        r.update(measured=red.median(), lo=lo, hi=hi,
                                 improved=float((red > 0).mean()),
                                 over_predicted=red.median() / p['realistic'])
                    if n == 'solar' and meth == 'srf' and i in NARROW_E:
                        r['minimum'] = np.mean([g.loc[(i, k), 'min_reduction'] for k in per])
                    rows.append(r)
    return pd.DataFrame(rows)


# --- the twin with the table's SRFs ------------------------------------------------

def table_srfs(table, instrument, period):
    r = table[(table['instrument'] == instrument) & (table['cal_period'] == period)]
    e, ld = (r[r['channel'] == c].iloc[0].to_dict() for c in ('E', 'Ld'))
    mE = srftable.model_from_row(e)
    d = e['fwhm_550'] - e['fwhm_gauss_550']         # shaped less Gaussian-equivalent width

    def e_srfs(sL, told):
        shaped = srf.ShapedFWHM(lambda l: mE.fwhm(l) + told, mE.shape, mE.shape_par)
        gauss = (lambda l: mE.fwhm(l) - d)
        return [('table', mE, shaped), ('truth_gauss', gauss, shaped),
                ('told_gauss', mE, lambda l: gauss(l) + told)]
    return srftable.model_from_row(ld), e_srfs


def shape_scene(args):
    i_case, instrument, period = args
    sL, e_srfs = table_srfs(srftable.load_srf_table(TABLE_CAL), instrument, period)
    _, w, _, _, gen = retrievals(i_case, i_case, sL=sL, e_srfs=e_srfs)
    sets, away = line_sets(w)
    rows = []
    for sc, name, rho in gen:
        if sc != 'realistic':
            continue
        d2 = {m: wm.second_difference(w, rho[m]) for m in ('linear', 'srf')}
        a = {m: {n: wm.rms_in_out(d2[m], sets[n], away) for n in ('solar', 'cahk')} for m in d2}
        rows.append(dict(system_id=instrument, cal_period=period, case=name,
                         away_ratio=a['srf']['solar'][1] / a['linear']['solar'][1],
                         **{n: 1 - a['srf'][n][2] / a['linear'][n][2] for n in ('solar', 'cahk')}))
    return rows


# --- what is left --------------------------------------------------------------------

def floor(m, n_boot=2000, seed=7):
    """Reachable reduction at a shared site, from the excess per unit of rho_w."""
    rng = np.random.default_rng(seed)
    m = m.assign(rel=m['excess_solar'] / m['rho_level'])
    rows = []
    for half in ('test', 'cal', 'both'):
        q = m if half == 'both' else m[m['split'] == half]
        for a, b in PARTNER.items():
            v = {k: q[(q['system_id'] == i) & (q['method'] == k[1])].sort_values(
                'sequence_time')['rel'].values
                 for k, i in ((('a', 'linear'), a), (('a', 'srf'), a), (('b', 'linear_scaled'), b))}
            lin, cor, fl = v[('a', 'linear')], v[('a', 'srf')], v[('b', 'linear_scaled')]
            k, j = (rng.integers(0, x.size, (n_boot, x.size)) for x in (lin, fl))
            med = (lambda x: np.median(x, axis=-1))
            reach = 1 - med(fl[j]) / med(lin[k])
            with np.errstate(divide='ignore'):          # a resample may have no excess at all
                ratio = med(cor[k]) / med(fl[j])
            rows.append(dict(half=half, system_id=a, partner=b, n=lin.size, n_partner=fl.size,
                             rel_linear=med(lin), rel_srf=med(cor), rel_partner=med(fl),
                             reachable=1 - med(fl) / med(lin),
                             reachable_lo=np.percentile(reach, 2.5),
                             reachable_hi=np.percentile(reach, 97.5),
                             srf_over_partner=med(cor) / med(fl),
                             srf_over_partner_lo=np.percentile(ratio, 2.5),
                             srf_over_partner_hi=np.percentile(ratio, 97.5)))
    return pd.DataFrame(rows)


GRID = np.arange(394.0, 900.0, 0.5)


def stacks(man):
    """{(instrument, method): (sequences x GRID) of rho_w'' / rho_w}."""
    out = {}
    for r in man.to_dict('records'):
        d = pd.read_parquet(r['path'], columns=['scan', 'wave'] + [
            'nosc_' + m for m in ('linear', 'linear_scaled', 'srf')])
        d = d[d['scan'] == -1]
        w = d['wave'].values
        band = (w >= wm.CORR_BAND[0]) & (w <= wm.CORR_BAND[1])
        for m in ('linear', 'linear_scaled', 'srf'):
            y = d['nosc_' + m].values.astype(float)
            z = wm.second_difference(w, y) / np.median(y[band])
            out.setdefault((r['system_id'], m), []).append(np.interp(GRID, w, z))
    return {k: np.array(v) for k, v in out.items()}


def common(st):
    """Correlations between the stacks of two instruments, near the solar lines."""
    s = wm.gate_masks(GRID)['solar']
    rows = []
    ids = sorted({k[0] for k in st})
    med = {(i, m): np.median(st[(i, m)], axis=0) for i in ids for m in ('linear', 'srf')}
    for i in ids:
        x = st[(i, 'srf' if i in NARROW_E else 'linear_scaled')]
        half = [np.median(x[k::2], axis=0) for k in (0, 1)]
        for j in ids:
            if j <= i:
                continue
            rows.append(dict(a=i, b=j, **{m: float(np.corrcoef(
                med[(i, m)][s], med[(j, m)][s])[0, 1]) for m in ('linear', 'srf')}))
        rows.append(dict(a=i, b='itself (odd / even)', srf=float(
            np.corrcoef(half[0][s], half[1][s])[0, 1])))
    return pd.DataFrame(rows)


def windows(st):
    """Roughness of the pattern's windows relative to their neighbours."""
    pat = srfcal.load_window_pattern(PATTERN_CAL)
    c = np.array(sorted(x for x in pat if 405 <= x <= 675))
    p = np.array([pat[x] for x in c])
    quiet = ~wm.line_mask(GRID)
    marked = np.isin(c, MARKED)
    rows = []
    rng = np.random.default_rng(8)
    for i in sorted({k[0] for k in st}):
        for m in ('linear', 'srf'):
            z = st[(i, m)]
            r = np.array([np.median(np.sqrt(np.mean(z[:, (np.abs(GRID - x) <= 5) & quiet] ** 2,
                                                    axis=1))) if ((np.abs(GRID - x) <= 5) &
                                                                  quiet).sum() >= 6 else np.nan
                          for x in c])
            ok = np.isfinite(r)
            lr = pd.Series(np.log(r[ok]))
            rel = (lr - lr.rolling(5, center=True, min_periods=3).median()).values
            k = marked[ok]
            obs = rel[k].mean() - rel[~k].mean()
            draw = [(lambda q: rel[q].mean() - np.delete(rel, q).mean())(
                rng.choice(rel.size, k.sum(), replace=False)) for _ in range(5000)]
            rho, pr = stats.spearmanr(np.abs(p[ok]), rel)
            rows.append(dict(system_id=i, method=m, n_windows=int(ok.sum()), n_marked=int(k.sum()),
                             marked_over_rest=float(np.exp(obs)),
                             p=float(np.mean(np.array(draw) >= obs)), spearman_abs_pattern=rho,
                             p_spearman=pr))
    return pd.DataFrame(rows)


# --- figures --------------------------------------------------------------------------

def figure(cmp, m, pred, fl, shp, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    col = {'HYPSTAR_122302': '#eda100', 'HYPSTAR_122304': '#1baf7a', 'HYPSTAR_120242': '#eb6834'}
    fig, axs = plt.subplots(1, 3, figsize=(17.5, 5.6))
    ax = axs[0]
    s = cmp[(cmp['half'] == 'test') & (cmp['line'] == 'solar')].set_index(['system_id', 'method'])
    order = ['HYPSTAR_122302', 'HYPSTAR_122304', 'HYPSTAR_120242']
    for i, inst in enumerate(order):
        for off, meth, c in ((-0.16, 'srf', '#1baf7a'), (0.16, 'ruddick2023', '#2a78d6')):
            r = s.loc[(inst, meth)]
            lo, hi = sorted((100 * r['predicted'], 100 * r['predicted_noise']))
            ax.plot([i + off] * 2, [lo, hi], color='#bbb', lw=11, solid_capstyle='butt',
                    label='twin: realistic to noise only' if i == 0 and off < 0 else None)
            ax.errorbar(i + off, 100 * r['measured'], yerr=[[100 * (r['measured'] - r['lo'])],
                                                            [100 * (r['hi'] - r['measured'])]],
                        marker='o', ms=8, color=c, lw=2, capsize=4,
                        label='%s, measured' % meth if i == 0 else None)
            if meth == 'srf':
                ax.plot([i + off - .13, i + off + .13], [100 * r['minimum']] * 2, color='#c0392b',
                        lw=2, ls='--', label='gate minimum' if i == 0 else None)
        f = fl[(fl['system_id'] == inst) & (fl['half'] == 'both')]
        if len(f):
            ax.plot(i - 0.16, 100 * f['reachable'].iloc[0], marker='_', ms=26, mew=3,
                    color='#7a5cc7', ls='', label='reachable, from the partner at the site (both '
                    'halves)' if inst == 'HYPSTAR_122304' else None)
    ax.axhline(0, color='#444', lw=0.8)
    ax.set_xticks(range(3))
    ax.set_xticklabels(['%s\n%d sequences%s' % (i[-6:], s.loc[(i, 'srf'), 'n'],
                                                ', low statistics' if i.endswith('242') else '')
                        for i in order])
    ax.set_ylabel('reduction of the excess, five solar lines (%)')
    ax.set_ylim(-12, 138)
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    ax.set_title('(a) measured and predicted, test half', fontsize=10, loc='left')
    ax = axs[1]
    names = ['cahk', 'G band', 'H beta', 'Mg b']
    for k, inst in enumerate(order[:2]):
        q = cmp[(cmp['half'] == 'test') & (cmp['system_id'] == inst) &
                (cmp['method'] == 'srf')].set_index('line').loc[names]
        x = np.arange(len(names)) + (k - 0.5) * 0.3
        ax.plot(x, 100 * q['predicted'], ls='', marker='_', ms=22, mew=3, color='#999',
                label='predicted (realistic)' if k == 0 else None)
        ax.errorbar(x, 100 * q['measured'], yerr=100 * np.array(
            [q['measured'] - q['lo'], q['hi'] - q['measured']]), ls='', marker='o', ms=7,
            capsize=4, color=col[inst], label=inst[-6:])
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(['Ca H/K'] + names[1:])
    ax.set_ylabel('reduction of the excess with srf (%)')
    ax.legend(fontsize=8.5, frameon=False)
    ax.set_title('(b) by line, test half', fontsize=10, loc='left')
    ax = axs[2]
    q = m.assign(rel=1e3 * m['excess_solar'] / m['rho_level'])
    pos, labs = 0, []
    for a, b in PARTNER.items():
        for inst, meth, c in ((a, 'linear', '#8a8a8a'), (a, 'srf', '#1baf7a'),
                              (b, 'linear_scaled', '#7a5cc7')):
            v = q[(q['system_id'] == inst) & (q['method'] == meth)]['rel'].values
            ax.plot(pos + np.random.default_rng(1).uniform(-.12, .12, v.size), v, ls='',
                    marker='o', ms=3.5, alpha=0.45, color=c)
            ax.plot([pos - .25, pos + .25], [np.median(v)] * 2, color=c, lw=3)
            labs.append('%s\n%s' % (inst[-6:], meth.replace('_', '\n')))
            pos += 1
    ax.axvline(2.5, color='#bbb', ls='--', lw=0.8)
    ax.set_xticks(range(pos))
    ax.set_xticklabels(labs, fontsize=8)
    ax.set_ylabel("excess of ρw'' / ρw (10⁻³ nm⁻²)")
    ax.set_title('(c) at the same site: VEIT (left), GAIT (right), both halves', fontsize=10,
                 loc='left')
    for ax in axs:
        ax.grid(alpha=0.25, lw=0.6)
        ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def spectra(man, m):
    """rho_w and rho_w'' before and after, one test sequence per water type: the clear-sky one
    whose ``linear`` excess is nearest the median.  Written outside the repository."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    os.makedirs(SPECTRA, exist_ok=True)
    out = []
    for water, (inst, site, meth) in EXAMPLES.items():
        q = m[(m['system_id'] == inst) & (m['site_code'] == site) & (m['split'] == 'test') &
              (m['sky'] == 'clear') & (m['method'] == 'linear')]
        t = q.loc[(q['excess_solar'] - q['excess_solar'].median()).abs().idxmin(), 'sequence_time']
        r = man[(man['site_code'] == site) & (man['sequence_time'] == t)].iloc[0]
        d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'nosc_linear', 'nosc_' + meth])
        d = d[(d['scan'] == -1) & d['wave'].between(392, 900)]
        w = d['wave'].values
        fig, axs = plt.subplots(2, 1, figsize=(12, 7.5), sharex=True)
        for k, c in (('linear', '#e34948'), (meth, '#1baf7a')):
            y = d['nosc_' + k].values.astype(float)
            axs[0].plot(w, y, color=c, lw=1, label=k)
            axs[1].plot(w, 1e4 * wm.second_difference(w, y), color=c, lw=0.8)
        for n in wm.LINES10:
            for ax in axs:
                ax.axvspan(wm.LINES10[n] - 5, wm.LINES10[n] + 5, color='#888', alpha=0.12, lw=0)
        axs[0].set_ylabel('ρw (no similarity correction)')
        axs[1].set_ylabel("ρw'' (10⁻⁴ nm⁻²), h = 1 nm")
        axs[1].set_xlabel('wavelength (nm)')
        axs[0].legend(frameon=False)
        axs[0].set_title('%s water: %s, %s, %s.  Unreleased data' % (water, site, inst, t),
                         loc='left', fontsize=10)
        fig.tight_layout()
        path = os.path.join(SPECTRA, 'rhow_%s_%s_%s.png' % (water, site, t))
        fig.savefig(path, dpi=150)
        lines = [ln for ax in axs for ln in ax.lines]
        out.append((path, os.path.getsize(path), len(lines), all(
            np.isfinite(ln.get_ydata()).mean() > 0.98 for ln in lines)))
        plt.close(fig)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description='measured against predicted')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    man = pd.read_parquet(MANIFEST)
    man = man[man['reproduced']]
    m = pd.read_parquet(METRICS)
    m = m[m['h'] == 1.0].reset_index(drop=True)
    pred, gate = pd.read_csv(PREDICTION), pd.read_csv(GATE)
    cmp = compare(m, pred, gate)
    n = len(twin.load_fields()['name'])
    jobs = [(i, r['system_id'], r['cal_period']) for r in gate.to_dict('records')
            if r['method'] == 'srf' for i in range(n)]
    with Pool(a.workers) as pool:
        shp = pd.DataFrame([r for x in pool.map(shape_scene, jobs) for r in x])
    shp = shp.groupby(['system_id', 'cal_period', 'case']).median().reset_index()
    fl = floor(m)
    st = stacks(man)
    co, win = common(st), windows(st)
    for x, name in ((cmp, ''), (shp, '_shape'), (fl, '_floor'), (co, '_common'),
                    (win, '_windows')):
        x.to_csv(os.path.join(WIGGLES_DIR, 'phase3_vs_prediction%s.csv' % name), index=False,
                 float_format='%.4g')
    figure(cmp, m, pred, fl, shp, os.path.join(FIG3, 'vs_prediction.png'))
    pd.set_option('display.width', 250, 'display.max_columns', 60, 'display.max_rows', 300)
    f3 = (lambda x: '%.3g' % x)
    print(cmp[cmp['system_id'].isin(NARROW_E)].to_string(index=False, float_format=f3))
    for x in (shp, fl, co, win):
        print('\n', x.to_string(index=False, float_format=f3))
    print('\nfigures of spectra (not for the repository): path, bytes, curves, finite')
    for r in spectra(man, m):
        print('  ', *r)


if __name__ == '__main__':
    main()
