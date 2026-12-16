"""Water vapour from E for every delivered sequence, and the water bands (L1A prompts task 9).

``hypernet.emod.fit_pwv`` (Setup #0 Q&A 5) on the mean native E of the 224 sequences: one
column per sequence from 715-735, 810-840 and 925-965 nm, at the exact SZA.  E's SRF is the
group's median width with the shape of task 8 (super-Gaussian p: the lab value for 120242
and 122302, 2.46 for 122304; Gaussian for the others), extrapolated beyond 865 nm as the
product does.

1. Column, error and failures by sky class and SZA (``l1a_pwv.csv``, one row per sequence;
   ``l1a_pwv_summary.csv``).
2. Plausibility, all clear sequences, flagged or not: site and season; change within a day; trend with air
   mass at one site and month (there should be none); the 820 and 936 nm bands against each
   other; the simple 805-845 nm column of task 7; the width of E changed by 0.1 nm.
3. The water bands on the ``cal`` half of the narrow-E instruments (``l1a_pwv_bands.csv``, medians; per sequence in ``$OS_COLOR/hypernet/
   wiggles/phase0/pwv_bands.parquet``).
   Ed on the L grid by ``linear`` and by ``srf`` with a fixed 15 mm, the fitted column
   snapped to the cached grid (7.5, 15, 30), and the fitted column exactly.  The SZA is
   snapped to 5 deg as in the product.  Over each band of ``emod.WATER_REGIONS``:

   - ``E/model``: structure left in E / Emod_E about a straight line, rms;
   - ``Ld/Ed`` and ``Lw/Ed``: rms of the ratio over its 21-px running median, minus 1
     (task 9 of Phase 2, where 15 mm made 936 nm worse);
   - ``model``: the true error of each method when the sky is the model with the fitted
     column and exact SZA, seen on the two grids: what the water error alone does.

   - ``alpha`` (added after the first run: the two ratios above are ruled by the sky's own
     absorption, not by the method).  The structure of Ld / Ed_linear is regressed on the
     change that ``srf`` would make, together with the band's depth and shift as seen by L
     (what a different light path makes).  1: the change is really in the data; 0: not.

The failure rule compares the 936 / 820 nm ratio with ``emod.PWV_BAND_RATIO`` = 1.24, the
median of the clear ``cal`` sequences found here in a first run that compared it with 1 and
failed 46 humid sequences of 224 (JXP, Q&A Task 9).  The median is printed as a check.

Lw is the delivered L1C mean.  No ``test`` sequence enters part 3.  Figures in
``figs/l1a/pwv.png``.  Run from the repository root::

    python -m hypernet.wiggles.l1a_pwv [--refit] [--workers N]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.ndimage import median_filter  # noqa: E402

from hypernet import edinterp, emod, srf, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import l1a_shape as ls  # noqa: E402
from hypernet.wiggles import l1a_window_pattern as wp  # noqa: E402

CSV = os.path.join(WIGGLES_DIR, 'l1a_pwv.csv')
#: JXP, Q&A Task 8: one shape for both periods of 122304.
P_FIELD_122304 = 2.46
METHODS = ('linear', 'srf 15 mm', 'srf snapped', 'srf fitted')


def group_models():
    """{(instrument, cal period): {'E': SRFModel, 'L': SRFModel}} from task 8's profiles."""
    t = pd.read_parquet(ls.PROFILES)
    out = {}
    for (inst, cal), g in t[(t['channel'] == 'E') & (t['kind'] == 'data')].groupby(ls.GROUP):
        p = (P_FIELD_122304 if inst.endswith('122304') else float(g['p_lab'].iloc[0])
             if inst in ls.NARROW else 2.0)
        out[inst, cal] = dict(E=ls.width_model(t, inst, cal, 'E', p),
                              L=ls.width_model(t, inst, cal, 'Ld', 2.0))
    return out


def wider(m, d):
    """``m`` with its FWHM raised by ``d`` nm."""
    return srf.ShapedFWHM(lambda lam: np.asarray(m.fwhm(lam)) + d, m.shape, m.shape_par)


def fit_one(a):
    r, m = a
    irr = whn_l1a.load_l1a_irr(r['L1A_IRR'])
    y, e, _ = srf.scan_errors(irr['scans'], flatten_px=whn_srf.FLATTEN_PX)
    f = emod.fit_pwv(irr['wave'], y, r['sza_l1a'], m['E'], err=e)
    g = emod.fit_pwv(irr['wave'], y, r['sza_l1a'], wider(m['E'], 0.1), err=e)
    d = {k: r[k] for k in ('row', 'site_code', 'sequence_time', 'system_id', 'cal_period', 'split',
                           'in_table', 'sky', 'ld_ed_750', 'sza_l1a', 'month')}
    d.update(airmass=float(emod.kasten_young_airmass(r['sza_l1a'])),
             **{k: f[k] for k in ('pwv', 'pwv_err', 'rel_err', 'chi2_nu', 'rms', 'ok')})
    d.update({'pwv_%s' % b: v for b, v in zip(('720', '820', '936'), f['pwv_bands'])})
    d.update({'shift_%s' % b: v for b, v in zip(('720', '820', '936'), f['shifts'])})
    return dict(d, flags=','.join(f['flags']), pwv_wider=g['pwv'])


def sequences():
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    s = pd.read_parquet(os.path.join(OUT, 'scale_fits.parquet'))
    s = s[s['channel'] == 'E'][['row', 'sequence_time', 'split', 'in_table']]
    q = idx.drop(columns=[c for c in ('split', 'in_table') if c in idx]).merge(
        s, on=['row', 'sequence_time'])
    return q[q['split'].isin(['cal', 'test'])].reset_index(drop=True)      # the 224


def refit(q, models, workers):
    jobs = [(r, models[r['system_id'], r['cal_period']]) for r in q.to_dict('records')]
    with get_context('spawn').Pool(workers) as pool:
        t = pd.DataFrame(pool.map(fit_one, jobs, chunksize=1))
    t.to_csv(CSV, index=False, float_format='%.5g')
    return t


# --- the bands --------------------------------------------------------------------------

def _hp(v):
    return v / median_filter(v, size=21, mode='nearest') - 1.0


def bands_one(a):
    r, m, scale, pwv = a
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    Lw = np.nanmean(whn_l1a.load_l1c(r['L1C_ALL'])['water_leaving_radiance'], axis=1)
    E, Ld = np.nanmean(irr['scans'], axis=1), np.nanmean(rad['Ld']['scans'], axis=1)
    wE, wL = ls._scaled(irr['wave'], scale['E']), ls._scaled(rad['wave'], scale['Ld'])
    sza = r['sza_l1a']
    ent = {'srf 15 mm': emod.emod_for(sza, 15.0), 'srf snapped': emod.emod_for(sza, pwv),
           'srf fitted': emod.emod_for(sza, pwv, pwv_exact=True)}
    true = emod._model_entry(emod.build_emod(sza, pwv_mm=pwv, cache=False),
                             emod.DIFFUSE_FRACTION)
    true = (true['lam'], true['E'])
    eT, lT = (srf.convolve_to_grid(*true, g, m[c]) for g, c in ((wE, 'E'), (wL, 'L')))

    def ed(method, spec):
        if method == 'linear':
            return np.interp(rad['wave'], irr['wave'], spec)
        return edinterp.interpolate_ed_to_l(wE, spec, wL, emod=ent[method], srf_irr=m['E'],
                                            srf_rad=m['L'], method='srf')
    rows = []
    with np.errstate(all='ignore'):
        Ed = {k: ed(k, E) for k in METHODS}
        Et = {k: ed(k, eT) / lT - 1 for k in METHODS}
        hp = {k: (_hp(Ld / v), _hp(Lw / v)) for k, v in Ed.items()}
        more = emod._model_entry(emod.build_emod(sza, pwv_mm=1.3 * pwv, cache=False),
                                 emod.DIFFUSE_FRACTION)
        depth = _hp(srf.convolve_to_grid(more['lam'], more['E'], wL, m['L']) / lT)
        slope = np.gradient(np.log(lT), wL)
        slope = slope - median_filter(slope, size=21, mode='nearest')
    for lo, hi in emod.WATER_REGIONS:
        hi = min(hi, 990.0)                          # the model ends at 1000 nm
        b, bE = (wL > lo) & (wL < hi), (wE > lo) & (wE < hi)
        for k in METHODS:
            d = dict(region='%d-%d' % (lo, hi), method=k, pwv=pwv)
            if k != 'linear':
                mE = emod.emod_on_grid(ent[k], wE, m['E'])
                d['E_model'] = wp.rms(ls._flat(wE[bE], E[bE] / mE[bE]))
                X = np.column_stack([_hp(Ed[k] / Ed['linear'])[b], depth[b], slope[b],
                                     np.ones(b.sum())])
                c, *_ = np.linalg.lstsq(X, hp['linear'][0][b], rcond=None)
                z = hp['linear'][0][b] - X @ c
                d['alpha'], d['alpha_left'] = c[0], wp.rms(z)
                d['alpha_err'] = float(np.sqrt(z @ z / (b.sum() - 4) *
                                               np.linalg.inv(X.T @ X)[0, 0]))
                X = X[:, 1:]
                d['alpha_left0'] = wp.rms(hp['linear'][0][b] - X @ np.linalg.lstsq(
                    X, hp['linear'][0][b], rcond=None)[0])
            d.update(Ld_Ed=wp.rms(hp[k][0][b]), Lw_Ed=wp.rms(hp[k][1][b]), model=wp.rms(Et[k][b]))
            rows.append(dict(d, **{c: r[c] for c in ('row', 'sequence_time', 'system_id',
                                                     'cal_period', 'sky', 'site_code')}))
    return pd.DataFrame(rows)


def band_test(q, t, models, workers):
    s = pd.read_parquet(os.path.join(OUT, 'scale_fits.parquet'))
    s = {k: g.set_index('channel')[['shift', 'stretch']].T.to_dict()
         for k, g in s.groupby(['row', 'sequence_time'])}
    p = t.set_index(['row', 'sequence_time'])
    jobs = [(r, models[r['system_id'], r['cal_period']], s[r['row'], r['sequence_time']],
             float(p.loc[(r['row'], r['sequence_time']), 'pwv']))
            for r in q[(q['split'] == 'cal') & q['system_id'].isin(ls.NARROW)].to_dict('records')
            if np.isfinite(p.loc[(r['row'], r['sequence_time']), 'pwv'])]
    with get_context('spawn').Pool(workers) as pool:
        return pd.concat(pool.map(bands_one, jobs, chunksize=1), ignore_index=True)


def figure(t, b):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cols = ('#2a78d6', '#eb6834', '#1baf7a', '#eda100', '#4a3aa7')
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), layout='constrained')
    g = t[t['sky'] == 'clear']
    for (s, v), c in zip(g.groupby('site_code'), cols):
        doy = pd.to_datetime(v['sequence_time'], format='%Y%m%dT%H%M').dt.dayofyear
        ax[0].plot(doy, v['pwv'], 'o', ms=4.5, color=c, label=s)
        ax[1].plot(v['pwv_820'], v['pwv_936'], 'o', ms=4, color=c)
    ax[0].set(xlabel='day of year', ylabel='fitted water vapour (mm)', ylim=(0, 72))
    ax[0].set_title('a. Clear sequences', loc='left', fontsize=10.5)
    ax[0].legend(frameon=False, fontsize=8.5, ncols=3, loc='upper left')
    z = [0, 1.05 * g[['pwv_820', 'pwv_936']].max().max()]
    ax[1].plot(z, z, '--', color='#8a8a86', lw=1)
    ax[1].set(xlabel='820 nm band alone (mm)', ylabel='936 nm band alone (mm)', xlim=z, ylim=z)
    ax[1].set_title('b. Two bands', loc='left', fontsize=10.5)
    u = b[(b['sky'] == 'clear')].pivot_table(index=['row', 'sequence_time', 'region'],
                                             columns='method', values='Ld_Ed')
    u = u.div(u['linear'], axis=0).groupby('region').median()
    for i, (k, c) in enumerate(zip(METHODS[1:], cols)):
        ax[2].bar(np.arange(len(u)) + (i - 1) * .26, u[k], .24, color=c, label=k)
    ax[2].axhline(1, color='#8a8a86', lw=1, ls='--')
    ax[2].set_xticks(range(len(u)), [r + ' nm' for r in u.index])
    ax[2].set_ylabel('structure in Ld / Ed, relative to linear')
    ax[2].set_title('c. Water bands, calibration half', loc='left', fontsize=10.5)
    ax[2].set_ylim(0, 1.25 * max(1, u[list(METHODS[1:])].max().max()))
    ax[2].legend(frameon=False, fontsize=8.5, ncols=3, loc='upper left')
    for a in ax:
        a.grid(axis='y', color='#eceae4', lw=.6)
        a.set_axisbelow(True)
        a.spines[['top', 'right']].set_visible(False)
    fig.savefig(os.path.join(WIGGLES_DIR, 'figs', 'l1a', 'pwv.png'), dpi=150)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--refit', action='store_true')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    q, models = sequences(), group_models()
    t = refit(q, models, a.workers) if a.refit or not os.path.exists(CSV) else \
        pd.read_csv(CSV, keep_default_na=True)
    t['flags'] = t['flags'].fillna('')
    pd.set_option('display.width', 220, 'display.max_columns', 40)
    print('%d sequences, %d ok; flags %s' % (len(t), t['ok'].sum(),
                                             t['flags'][~t['ok']].value_counts().to_dict()))
    t['sza_bin'] = pd.cut(t['sza_l1a'], [0, 35, 50, 60, 90], labels=['<35', '35-50', '50-60', '>60'])
    S = []
    for by in ('sky', 'sza_bin', 'system_id', 'site_code'):
        s = t.groupby(by, observed=True).agg(
            n=('ok', 'size'), fail=('ok', lambda v: 1 - v.mean()), pwv=('pwv', 'median'),
            rel_err=('rel_err', 'median'), rel_err_max=('rel_err', 'max'), rms=('rms', 'median'))
        u = t.assign(r=t['pwv_936'] / t['pwv_820'], r7=t['pwv_720'] / t['pwv_820'],
                     w=t['pwv_wider'] / t['pwv']).groupby(by, observed=True)
        s['r936_820'], s['r720_820'] = u['r'].median(), u['r7'].median()
        s['r936_820_sd'], s['wider_0.1nm'] = u['r'].std(), u['w'].median()
        S.append(s.reset_index().rename(columns={by: 'value'}).assign(by=by))
    S = pd.concat(S)
    S.to_csv(os.path.join(WIGGLES_DIR, 'l1a_pwv_summary.csv'), index=False, float_format='%.4g')
    print(S.round(3).to_string(index=False))
    print('\nfailures\n', t[~t['ok']][['row', 'sequence_time', 'sky', 'sza_l1a', 'pwv', 'rel_err',
                                       'pwv_720', 'pwv_820', 'pwv_936', 'flags']].round(2)
          .to_string(index=False))

    r = np.log(t['pwv_936'] / t['pwv_820'])
    r0 = r[(t['split'] == 'cal') & (t['sky'] == 'clear')].median()
    far = (r - r0).abs() > np.log(emod.PWV_MAX_BAND_RATIO)
    print('ratio 936/820: clear cal median %.3f; failures if compared with it: %d (%s)' % (
        np.exp(r0), far.sum(), t[far].groupby('sky').size().to_dict()))
    wet = pd.cut(t['pwv_820'], [0, 10, 20, 30, 60])
    print('by the 820 nm column (mm):\n' + t.assign(ratio=np.exp(r), fail=~t['ok']).groupby(
        wet, observed=True)[['ratio', 'fail']].agg(['median', 'mean', 'size']).round(2).to_string())
    print('rms of the fit, failed %.4f, ok %.4f' % (t[~t['ok']]['rms'].median(),
                                                   t[t['ok']]['rms'].median()))
    c = t[(t['sky'] == 'clear')].copy()                      # failed ones too: no selection
    print('\nclear: median pwv by site and season (n)')
    c['season'] = c['month'].map(lambda m: ('DJF', 'MAM', 'JJA', 'SON')[int(m) % 12 // 3])
    print(c.pivot_table(index='site_code', columns='season', values='pwv',
                        aggfunc=['median', 'min', 'max', 'size']).round(1).to_string())
    c['day'] = c['sequence_time'].str[:8]
    d = c.groupby(['site_code', 'system_id', 'day']).agg(
        n=('pwv', 'size'), r=('pwv', lambda v: v.max() / v.min()), dm=('airmass', np.ptp))
    d = d[d['n'] > 1]
    print('same day and instrument: %d days, max/min median %.3f, 90 %% %.3f (air mass range '
          'median %.2f)' % (len(d), d['r'].median(), d['r'].quantile(.9), d['dm'].median()))
    e = c.groupby(['site_code', 'day'])
    v = [(g['pwv'].max() / g['pwv'].min()) for _, g in e if g['system_id'].nunique() > 1]
    print('same day, two instruments: %d days%s' % (len(v), ', max/min median %.3f' % np.median(v)
                                                    if v else ''))
    g = c['site_code'] + c['month'].astype(int).astype(str) + c['sequence_time'].str[:4]
    for lab, x in (('air mass', c['airmass']),):
        s, se, n = ls.slope(x, np.log(c['pwv']), g)
        print('ln pwv on %s within site, month and year: %+.3f +- %.3f (n %d)' % (lab, s, se, n))
        s, se, n = ls.slope(x, np.log(c['pwv_936'] / c['pwv_820']), c['system_id'] + c['cal_period'])
        print('ln(936/820) on %s: %+.3f +- %.3f' % (lab, s, se))
    f = pd.read_parquet(wp.FITS)
    f = f[(f['variant'] == 'hsrs') & (f['channel'] == 'E')].drop_duplicates(['row', 'sequence_time'])
    j = c.merge(f[['row', 'sequence_time', 'water_mm']], on=['row', 'sequence_time'])
    r = j['water_mm'] / j['airmass'] / j['pwv']
    print('task 7 column / this one: median %.3f, sd %.3f, correlation %.3f (n %d)' % (
        r.median(), r.std(), np.corrcoef(j['water_mm'] / j['airmass'], j['pwv'])[0, 1], len(j)))

    b = band_test(q, t, models, a.workers)
    b.to_parquet(os.path.join(OUT, 'pwv_bands.parquet'))
    b.assign(clear=b['sky'] == 'clear').groupby(
        ['clear', 'system_id', 'cal_period', 'region', 'method'])[
            ['E_model', 'Ld_Ed', 'Lw_Ed', 'model', 'alpha', 'alpha_err', 'pwv']].median().join(
        b.assign(clear=b['sky'] == 'clear').groupby(
            ['clear', 'system_id', 'cal_period', 'region', 'method']).size().rename('n')
    ).to_csv(os.path.join(WIGGLES_DIR, 'l1a_pwv_bands.csv'), float_format='%.4g')
    w = [dict(instrument=k[0], cal_period=k[1], lam=z, **{'%s_%s' % (n, c): float(getattr(m[c], n)(z))
                                                        for n in ('fwhm', 'fwhm_err') for c in 'EL'})
         for k, m in models.items() if k[0] in ls.NARROW for z in (720., 820., 936.)]
    print('\nSRF widths in the water bands (the windows end at 865 nm)\n' +
          pd.DataFrame(w).round(2).to_string(index=False))
    n = b.drop_duplicates(['row', 'sequence_time'])
    print('\nWATER BANDS: %d cal sequences of the narrow-E instruments (%s)' % (
        len(n), n['sky'].value_counts().to_dict()))
    ix = ['row', 'sequence_time', 'sky', 'region']
    for sky, g in (('clear', b[b['sky'] == 'clear']), ('not clear', b[b['sky'] != 'clear'])):
        print('-- ' + sky)
        for m in ('E_model', 'Ld_Ed', 'Lw_Ed', 'model'):
            w = g.pivot_table(index=ix, columns='method', values=m)
            o = w.groupby('region').median() * 100
            if 'linear' in w:
                o = o.join((w['srf fitted'] < w['linear']).groupby('region').mean()
                           .rename('fitted better than linear'))
            o = o.join((w['srf fitted'] < w['srf 15 mm']).groupby('region').mean()
                       .rename('fitted better than 15 mm'))
            print('%s (medians, %%)\n%s' % (m, o.round(2).to_string()))
    g = b[(b['sky'] == 'clear') & (b['method'] != 'linear')]
    print('alpha: is the srf change in the data? (clear; median, sem, fraction above 0; rms left '
          'with and without it, %)')
    print(g.groupby(['region', 'method']).agg(
        alpha=('alpha', 'median'), sem=('alpha', lambda v: 1.2533 * v.std() / np.sqrt(len(v))),
        err_one=('alpha_err', 'median'), positive=('alpha', lambda v: (v > 0).mean()),
        left=('alpha_left', lambda v: 100 * v.median()),
        left_without=('alpha_left0', lambda v: 100 * v.median())).round(2).to_string())
    print(g[g['method'] == 'srf fitted'].groupby(['region', 'system_id', 'cal_period'])['alpha']
          .agg(['median', 'size']).round(2).to_string())
    w = b[(b['sky'] == 'clear') & (b['region'] == '890-990')]
    print('936 region, Ld/Ed relative to linear, by instrument')
    z = w.pivot_table(index=['system_id', 'cal_period', 'row', 'sequence_time'], columns='method',
                      values='Ld_Ed')
    print(z.div(z['linear'], axis=0).groupby(level=[0, 1]).median().round(2).to_string())
    figure(t, b)


if __name__ == '__main__':
    main()
