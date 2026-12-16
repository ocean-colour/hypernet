"""SRF widths from L1A against the Release 2 L2 rows of the SRF table (L1A prompts,
task 3).

For every ``release2_l2b`` row of ``hypernet/data/srf_table.csv`` (instrument x channel x
calibration period), the same statistic on the same sequences: per 10 nm window the
median over the clear sequences (both halves of the split), then the FWHM(lambda)
quadratic (``phase1_instrument._aggregate``).  The L2 side is rebuilt from the
per-sequence fits and must reproduce the table's coefficients.  Like is compared with
like: the row's own shape, and for the narrow-E rows (super-Gaussian at the lab p) also
the Gaussian pair, as extra lines with ``table_row`` False.

The two routes differ in two ways: the L2 irradiance was interpolated onto the L grid
(modelled in the fit), and the L2 fits are unweighted, for want of a per-pixel error.
``--unweighted`` refits the L1A means without weights, so the weighting can be told from
the rest; these columns end in ``_unw``.

Columns: ``fwhm_l2``, ``fwhm_l1a``, ``d`` = L1A - L2 (nm) at 400, 550 and 700 nm and as
the median over 400-680 nm (``_med``, the band of the table's ``delta_fwhm``);
``d_med_cal`` uses the clear ``cal`` sequences only on the L1A side; ``d_pair`` the median
over sequences of the per-sequence difference (median over the windows in 400-680 nm) and
``d_pair_err`` = 1.2533 sd / sqrt(n).  ``_eq``: the quadratic
with equal window weights.  The table's weights are 1.25 MAD / sqrt(n) per window, which
for a few sequences are themselves noisy.  ``within_tol``: |d_med| <= 0.07 nm;
``within_tol_all``: also at 400, 550 and 700 nm.  ``delta_fwhm_*`` = Gaussian FWHM_Ld -
FWHM_E and the method it gives (gate G1's rule), and ``class_flip``.

Run from the repository root::

    python -m hypernet.wiggles.l1a_vs_l2_fwhm [--unweighted]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import edinterp, srf, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import DATA_DIR, OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.phase0b_fit_all import KEYS, lab_p, sequences  # noqa: E402
from hypernet.wiggles.phase1_instrument import SG_TEMPLATE, _aggregate, _clear  # noqa: E402

TOL = 0.07  # nm on FWHM_E (gate G0; Phase 1)
LAMS = (400.0, 550.0, 700.0)
BAND = np.arange(400.0, 680.5, 1.0)
UNW = os.path.join(OUT, 'template_fits_unweighted.parquet')


def _unweighted(r):
    ref = whn_srf.load_reference('air')
    chans = whn_srf.channel_spectra(whn_l1a.load_l1a_irr(r['L1A_IRR']),
                                    whn_l1a.load_l1a_rad(r['L1A_RAD']))
    p, _ = lab_p(r['system_id'], r['cal_period'].split('/')[-1])
    out = []
    for ch, fit in (('E', 'gauss'), ('E', 'sg_lab'), ('Ld', 'gauss')):
        w, sc = chans[ch]
        t = whn_srf._template(w, np.nanmean(sc, axis=1), None, ref, fit, p)
        out.append(t.assign(channel=ch, fit=fit, **{k: r[k] for k in KEYS}))
    return pd.concat(out, ignore_index=True)


def fit_unweighted(workers=14):
    seqs = sequences(pd.read_parquet(os.path.join(OUT, 'request_index.parquet')))
    with get_context('spawn').Pool(workers) as pool:
        t = pd.concat(pool.map(_unweighted, seqs.to_dict('records'), chunksize=4),
                      ignore_index=True)
    t.to_parquet(UNW)


def model(t, channel, shape_par=None, equal=False):
    """Quadratic through the per-window medians; ``equal``: every window the same
    weight instead of 1.25 MAD / sqrt(n)."""
    kw = dict(shape='supergauss', shape_par=shape_par) if shape_par else {}
    a = _aggregate(t)
    if equal:
        a = a.assign(fwhm_err=0.05)
    return srf.SRFModel.from_lines(channel, a, scale_cov=True, **kw)


def pairs(l1, l2):
    """Per-sequence L1A - L2 width: median over windows, then over sequences."""
    k = ['site_code', 'sequence_time', 'name']
    m = l1[k + ['fwhm', 'lam_center']].merge(l2[k + ['fwhm']], on=k, suffixes=('_1', '_2'))
    m = m[(m['lam_center'] >= BAND[0]) & (m['lam_center'] <= BAND[-1])]
    d = (m['fwhm_1'] - m['fwhm_2']).groupby(m['site_code'] + m['sequence_time']).median()
    return float(d.median()), float(1.2533 * d.std(ddof=1) / np.sqrt(len(d))), len(d)


def compare():
    tab = pd.read_csv(os.path.join(DATA_DIR, 'srf_table.csv'))
    tab = tab[tab['source'] == 'release2_l2b']
    l1 = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    l1 = l1[l1['ok'] & (l1['ld_ed_750'] < 0.05)]
    un = pd.read_parquet(UNW) if os.path.exists(UNW) else None
    if un is not None:
        un = un[un['ok'] & (un['ld_ed_750'] < 0.05)]
    r2 = _clear(pd.read_parquet(os.path.join(OUT, 'release2_template.parquet')))
    sg = _clear(pd.read_parquet(SG_TEMPLATE))
    sg = sg[sg['fit'] == 'fixed'].assign(channel='E')

    def pick(t, r, fit=None):
        g = t[(t['system_id'] == r['instrument']) & (t['cal_period'] == r['cal_period']) &
              (t['channel'] == r['channel'])]
        return g if fit is None else g[g['fit'] == fit]

    rows, gauss = [], {}
    for _, r in tab.iterrows():
        shaped = r['shape'] == 'supergauss'
        for is_sg in ((True, False) if shaped else (False,)):
            fit, p = ('sg_lab', r['shape_p']) if is_sg else ('gauss', None)
            a, b = pick(l1, r, fit), pick(sg if is_sg else r2, r)
            # the same sequences on both sides
            seq = set(a['sequence_time']) & set(b['sequence_time'])
            n2 = b['sequence_time'].nunique()
            if is_sg:
                assert abs(a['p_lab'].iloc[0] - p) < 1e-4, (r['instrument'], p)
            m2 = model(b, r['channel'], p)
            if is_sg == shaped:
                assert n2 == r['n_sequences'] and np.allclose(
                    m2.coeffs, r[['c0', 'c1', 'c2']].astype(float), atol=2e-4), r['instrument']
            a = a[a['sequence_time'].isin(seq)]
            m1 = model(a, r['channel'], p)
            mc = model(a[a['in_table'].astype(bool)], r['channel'], p)
            d = dict(instrument=r['instrument'], channel=r['channel'],
                     cal_period=r['cal_period'], shape='supergauss' if is_sg else 'gauss',
                     shape_p=p if p else np.nan, table_row=is_sg == shaped, n_l2=n2,
                     n_l1a=len(seq), n_cal=a.loc[a['in_table'].astype(bool),
                                                 'sequence_time'].nunique())
            mu = None
            if un is not None:
                u = pick(un, r, fit)
                mu = model(u[u['sequence_time'].isin(seq)], r['channel'], p)
            for lab, lam in [('%d' % x, x) for x in LAMS] + [('med', BAND)]:
                f2, f1 = np.median(m2.fwhm(lam)), np.median(m1.fwhm(lam))
                d.update({'fwhm_l2_' + lab: f2, 'fwhm_l1a_' + lab: f1, 'd_' + lab: f1 - f2})
            d['fwhm_err_l1a_550'], d['fwhm_err_l2_550'] = m1.fwhm_err(550.), m2.fwhm_err(550.)
            d['d_med_cal'] = np.median(mc.fwhm(BAND)) - d['fwhm_l2_med']
            d['d_med_unw'] = np.median(mu.fwhm(BAND)) - d['fwhm_l2_med'] if mu else np.nan
            eq = [model(x, r['channel'], p, equal=True) for x in
                  (b, a, a[a['in_table'].astype(bool)])]
            d['d_med_eq'] = np.median(eq[1].fwhm(BAND)) - np.median(eq[0].fwhm(BAND))
            d['d_med_cal_eq'] = np.median(eq[2].fwhm(BAND)) - np.median(eq[0].fwhm(BAND))
            d['d_pair'], d['d_pair_err'], _ = pairs(a, b)
            d['offset_l2'], d['offset_l1a'] = m2.offset, m1.offset
            d['within_tol'] = abs(d['d_med']) <= TOL
            d['within_tol_all'] = d['within_tol'] and all(abs(d['d_%d' % x]) <= TOL for x in LAMS)
            rows.append(d)
            if not is_sg:
                gauss[r['instrument'], r['cal_period'], r['channel']] = (m2, m1, mc, *eq)
    t = pd.DataFrame(rows)
    for i, r in t.iterrows():
        E, L = (gauss[r['instrument'], r['cal_period'], c] for c in ('E', 'Ld'))
        for k, s in enumerate(('l2', 'l1a', 'l1a_cal', 'l2_eq', 'l1a_eq', 'l1a_cal_eq')):
            x = edinterp.delta_fwhm(E[k], L[k])
            t.loc[i, 'delta_fwhm_' + s] = x
            t.loc[i, 'method_' + s] = 'srf' if x >= edinterp.SRF_THRESHOLD - 1e-9 else 'linear'
    t['class_flip'] = t['method_l2'] != t['method_l1a']
    return t.sort_values(['instrument', 'cal_period', 'channel', 'table_row'],
                         ascending=[True, True, True, False]).reset_index(drop=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description='L1A vs Release 2 SRF widths')
    ap.add_argument('--unweighted', action='store_true', help='(re)make the unweighted fits')
    a = ap.parse_args(argv)
    if a.unweighted:
        fit_unweighted()
    t = compare()
    t.to_csv(os.path.join(WIGGLES_DIR, 'l1a_vs_l2_fwhm.csv'), index=False, float_format='%.4f')
    pd.set_option('display.width', 250, 'display.max_columns', 40)
    print(t[['instrument', 'channel', 'cal_period', 'shape', 'n_l1a', 'n_cal', 'fwhm_l2_550',
             'fwhm_l1a_550', 'd_400', 'd_550', 'd_700', 'd_med', 'd_med_cal', 'd_med_unw',
             'd_med_eq', 'd_med_cal_eq', 'd_pair', 'd_pair_err', 'within_tol']].round(3).to_string())
    print(t[t['channel'] == 'E'].drop_duplicates(['instrument', 'cal_period'])[
        ['instrument', 'cal_period'] + [c for c in t if c.startswith('delta_')] +
        ['class_flip']].round(3).to_string())
    e = t[(t['channel'] == 'E') & t['table_row']]
    print('E rows within %.2f nm: %d of %d (all wavelengths: %d); class flips: %d' % (
        TOL, e['within_tol'].sum(), len(e), e['within_tol_all'].sum(), e['class_flip'].sum()))


if __name__ == '__main__':
    main()
