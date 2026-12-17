"""The final SRF table and window pattern, from every clear sequence (L1A prompts, task 19).

Same recipe as the ``cal``-half products of tasks 7-10, on the clear sequences of both halves
(83 ``cal`` + 82 ``test``), so nothing scored with it is a hold-out result:

- the window pattern (``l1a_window_pattern.group_patterns`` and ``common``);
- each sequence's shift and stretch with that pattern removed, and their medians per
  calibration period (the snippet's scales);
- the widths: median per 10 nm window, quadratic with equal window weights, covariance scaled
  by the residuals;
- the E shapes JXP chose at gate G0: the lab p on 120242 and 122302, 2.46 on 122304, Gaussian
  elsewhere.  The shape rule is run again on all sequences as a check (``shape_p_field``); it
  does not choose.

The window fits of task 3 exist for all 224 sequences.  Tasks 7 and 8 fitted the ``cal`` half
only, so ``--refit`` runs their fits on the clear ``test`` sequences.  Before anything is
written, the same code on the ``cal`` half must give ``srf_table_cal.csv`` and
``wavescale_window_pattern_cal.csv`` back.

Writes ``hypernet/data/srf_table.csv``, ``wavescale_window_pattern.csv`` (the L2 versions are
``*_pre_l1a.csv``) and ``srf_table_sequences.csv``, the sequences behind each row.  In the table,
``provisional`` is False, and ``sites``, ``first_sequence``, ``last_sequence``, ``n_cal`` and
``n_test`` say what a row rests on.  ``hypernet/wiggles/final_table_compare.csv`` sets it against
the ``cal``-half and the L2 tables.  Run from the repository root::

    python -m hypernet.wiggles.final_table [--refit] [--workers 12]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import srfcal, srftable  # noqa: E402
from hypernet.wiggles import DATA_DIR, OUT, TABLE_L2, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import l1a_shape as ls  # noqa: E402
from hypernet.wiggles import l1a_window_pattern as wp  # noqa: E402
from hypernet.wiggles import phase2_srf_table as st  # noqa: E402

TABLE = os.path.join(DATA_DIR, 'srf_table.csv')
SEQUENCES = os.path.join(DATA_DIR, 'srf_table_sequences.csv')
PATTERN = os.path.join(DATA_DIR, 'wavescale_window_pattern.csv')
COMPARE = os.path.join(WIGGLES_DIR, 'final_table_compare.csv')
FITS_TEST = os.path.join(OUT, 'window_pattern_fits_test.parquet')
PROFILES_TEST = os.path.join(OUT, 'shape_profiles_test.parquet')
NOTE = 'all clear L1A sequences (both halves), equal window weights'
KEY = ['instrument', 'cal_period', 'channel']


def clear_sequences():
    """The clear sequences of both halves, from the request index."""
    q = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    return q[q['split'].isin(['cal', 'test']) & (q['sky'] == 'clear')].reset_index(drop=True)


def refit(workers):
    """Tasks 7 and 8's fits on the clear ``test`` sequences."""
    q = clear_sequences()
    q = q[q['split'] == 'test'].assign(in_table=True)
    s = pd.read_parquet(os.path.join(OUT, 'srf_models.parquet'))
    s = {k: g for k, g in s.groupby(['row', 'sequence_time'])}
    jobs = []
    for r in q.to_dict('records'):
        g = s[r['row'], r['sequence_time']]
        t = g[g['method'] == 'template'].set_index('channel', drop=False)
        jobs.append((r, {c: t.loc[c].to_dict() for c in wp.CHANNELS}))
    ctx = get_context('spawn')
    with ctx.Pool(workers, wp._init) as pool:
        f = pd.concat([o[0] for o in pool.map(wp.fit_one, jobs, chunksize=1)], ignore_index=True)
    f.to_parquet(FITS_TEST)
    water = f[(f['variant'] == 'hsrs') & (f['channel'] == 'E')].drop_duplicates(
        ['row', 'sequence_time']).set_index(['row', 'sequence_time'])['water_mm']
    jobs2 = []
    for r, m in jobs:
        k = (r['row'], r['sequence_time'])
        g = s[k]
        mods = {m1: ([h.iloc[0][c] for c in ('c0', 'c1', 'c2')], h.iloc[0]['lam_ref'],
                     h.iloc[0]['lam_scale']) for m1, h in g[g['channel'] == 'E'].groupby('method')}
        jobs2.append((dict(r, water_mm=water[k], p_lab=m['E']['p_lab']), mods))
    with ctx.Pool(workers, ls._init) as pool:
        p = pd.concat(pool.map(ls.fit_one, jobs2, chunksize=1), ignore_index=True)
    lab = pd.DataFrame([dict(row=r['row'], sequence_time=r['sequence_time'], p_lab=r['p_lab'])
                        for r, _ in jobs2])
    p.merge(lab, on=['row', 'sequence_time']).to_parquet(PROFILES_TEST)
    print('%d clear test sequences fitted' % len(jobs))


def pattern(f):
    """The pattern table (tasks 7) of the window fits ``f``."""
    f = f[f['channel'] != 'Lu']
    P = wp.group_patterns(f)
    q = P.T.groupby(level=['system_id', 'channel']).mean().T
    return pd.DataFrame(dict(pattern=wp.common(P), scatter=q.std(axis=1),
                             n_groups=q.notna().sum(axis=1),
                             pattern_telluric=wp.common(wp.group_patterns(f, 'telluric'))))


def scales(w, pat):
    """Shift and stretch per sequence and channel from the window offsets of task 3."""
    meta = ['system_id', 'cal_period', 'channel', 'row', 'site_code', 'sequence_time']
    rows = []
    for k, g in w[w['channel'].isin(['E', 'Ld'])].groupby(meta):
        r = srfcal.scale_from_windows(g, pat)
        rows.append(dict(zip(meta, k), shift=r['shift'], stretch=r['stretch'], ok=r['ok']))
    return pd.DataFrame(rows).rename(columns={'system_id': 'instrument'})


def _pick(t, keys):
    return t[pd.MultiIndex.from_frame(t[['row', 'sequence_time']]).isin(keys)]


def build(q, fits, prof, note, provisional):
    """(table, pattern table) from the sequences ``q``, the pattern fits and the profiles."""
    keys = pd.MultiIndex.from_frame(q[['row', 'sequence_time']])
    pat = pattern(_pick(fits, keys))
    w = _pick(pd.read_parquet(os.path.join(OUT, 'scale_windows.parquet')), keys)
    prof = _pick(prof, keys)
    d = prof[(prof['kind'] == 'data') & (prof['channel'] == 'E')]
    t, _ = st.l1a_table(dict(
        fits=_pick(pd.read_parquet(os.path.join(OUT, 'template_fits.parquet')), keys), prof=prof,
        seqm=_pick(pd.read_parquet(os.path.join(OUT, 'srf_models.parquet')), keys),
        rule=ls.rule(d), note=note, provisional=provisional),
        scales(w, pat['pattern'].round(4).to_dict()))
    return t, pat


def provenance(t, q):
    """Adds what each row rests on; returns also the list of sequences."""
    g = q.groupby(['system_id', 'cal_period'])
    s = g.agg(sites=('site_code', lambda v: '+'.join(sorted(set(v)))),
              first_sequence=('sequence_time', 'min'), last_sequence=('sequence_time', 'max'),
              n_cal=('split', lambda v: int((v == 'cal').sum())),
              n_test=('split', lambda v: int((v == 'test').sum()))).reset_index()
    t = t.merge(s.rename(columns={'system_id': 'instrument'}), on=['instrument', 'cal_period'],
                how='left', validate='m:1')
    assert (t['n_cal'] + t['n_test'] == t['n_sequences']).all()
    seq = q[['system_id', 'cal_period', 'site_code', 'sequence_time', 'row', 'split']].rename(
        columns={'system_id': 'instrument', 'row': 'request_row'})
    return t, seq.sort_values(['instrument', 'cal_period', 'sequence_time', 'site_code'])


def differences(new, csv):
    """Largest |difference| of the numbers of a table from a committed CSV, and whether the
    texts agree."""
    old = pd.read_csv(csv)
    num = [c for c in old.columns if pd.api.types.is_float_dtype(old[c])]
    a, b = new[num].astype(float).values, old[num].values
    assert (np.isnan(a) == np.isnan(b)).all()
    txt = [c for c in ('instrument', 'channel', 'cal_period', 'method', 'shape') if c in old]
    return float(np.nanmax(np.abs(a - b) / np.maximum(np.abs(b), 1e-3))), bool(
        (new[txt].astype(str).values == old[txt].astype(str).values).all())


def compare(t):
    """Each row against the ``cal``-half table and the L2 one (its preferred row)."""
    cols = ['fwhm_550', 'fwhm_gauss_550', 'shape_p', 'shape_p_field', 'delta_fwhm', 'method',
            'scale_shift', 'scale_stretch', 'n_sequences']
    out = t[KEY + cols + ['delta_fwhm_err', 'fwhm_err_550', 'lab_dfwhm']]
    old = pd.read_csv(TABLE_L2)
    old = old.assign(_r=old['source'].map(srftable.SOURCE_RANK)).sort_values('_r').drop_duplicates(KEY)
    for name, o in (('cal', pd.read_csv(st.TABLE_CAL)), ('l2', old)):
        out = out.merge(o[KEY + cols].rename(columns={c: '%s_%s' % (name, c) for c in cols}),
                        on=KEY, how='left', validate='1:1')
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description='the final SRF table and window pattern')
    ap.add_argument('--refit', action='store_true')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    if a.refit or not (os.path.exists(FITS_TEST) and os.path.exists(PROFILES_TEST)):
        refit(a.workers)
    q = clear_sequences()
    cal = q[q['split'] == 'cal']
    fits = pd.concat([pd.read_parquet(wp.FITS), pd.read_parquet(FITS_TEST)], ignore_index=True)
    prof = pd.concat([pd.read_parquet(ls.PROFILES), pd.read_parquet(PROFILES_TEST)],
                     ignore_index=True)
    t0, p0 = build(cal, fits, prof, 'check', True)
    (d, same), (dp, _) = differences(t0, st.TABLE_CAL), differences(p0.reset_index(), wp.PATTERN)
    print('cal half rebuilt: largest relative difference, table %.1e, pattern %.1e; texts equal: %s'
          % (d, dp, same))
    assert same and d < 1e-2 and dp < 5e-2       # rounding of the CSVs; the pattern has 4 decimals
    t, p = build(q, fits, prof, NOTE, False)
    t, seq = provenance(t, q)
    t.to_csv(TABLE, index=False, float_format='%.6g')
    p.to_csv(PATTERN, float_format='%.4f')
    seq.to_csv(SEQUENCES, index=False)
    c = compare(t)
    c.to_csv(COMPARE, index=False, float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    print('%d rows, %d sequences; pattern rms %.3f nm, largest change from the cal half %.3f nm'
          % (len(t), len(q), wp.rms(p['pattern']), (p['pattern'] - p0['pattern']).abs().max()))
    print(c[KEY + ['n_sequences', 'cal_n_sequences', 'fwhm_gauss_550', 'cal_fwhm_gauss_550',
                   'l2_fwhm_gauss_550', 'fwhm_550', 'cal_fwhm_550', 'scale_shift',
                   'cal_scale_shift', 'scale_stretch', 'cal_scale_stretch']].round(3).to_string())
    print(c[c['channel'] == 'E'][KEY[:2] + ['delta_fwhm', 'delta_fwhm_err', 'cal_delta_fwhm',
                                            'l2_delta_fwhm', 'lab_dfwhm', 'method', 'cal_method',
                                            'shape_p', 'shape_p_field', 'cal_shape_p_field']]
          .round(3).to_string())
    return t


if __name__ == '__main__':
    main()
