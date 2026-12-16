"""Numbers for the final gate G0 (L1A prompts, task 11; plan §4).

One row per instrument x calibration period, ``cal`` half, clear sky, collected from the
products of tasks 3-10, plus three checks made here:

- **(a)** the class margin: ``delta_fwhm`` (``srf_table_cal.csv``) with one sequence left out
  at a time (``dfwhm_loo_min/max``), with the old window weights (``dfwhm_mad``), and
  without any curve: ``dfwhm_win``, the median over the windows in 400-680 nm of the median
  over the sequences of FWHM_Ld - FWHM_E (``dfwhm_win_lo/hi``: the range when one sequence is
  left out).  The ``test`` half is not used;
- **(b)** ``std_*`` and ``anom_std_*``: task 4's spreads (all sequences, both halves);
- **(c)** the scale error at 390 and 870 nm (shift -/+ stretch), pattern removed: the median
  over the sequences, its error 1.2533 sd / sqrt(n), and ``sd``, the spread of single
  sequences about the period median, i.e. what a fallback to that median costs at most (it
  contains the noise of the single fits, whose median error is ``fit_err``).

Writes ``hypernet/wiggles/l1a_g0_numbers.csv`` and prints it.  Run from the repository root:
``python -m hypernet.wiggles.l1a_g0_numbers``.
"""
import os

import numpy as np
import pandas as pd

from hypernet import edinterp, srf
from hypernet.wiggles import DATA_DIR, OUT, WIGGLES_DIR
from hypernet.wiggles.phase1_instrument import _aggregate
from hypernet.wiggles.phase2_srf_table import COMPARE, TABLE_CAL, _equal
from hypernet.wiggles.phase2_wavescale import L1A_SCALES

ENDS = {'390': -1.0, '870': 1.0}        # (lambda - 630) / 240
CSV = os.path.join(WIGGLES_DIR, 'l1a_g0_numbers.csv')


def curve_dfwhm(g):
    m = {}
    for c in ('E', 'Ld'):
        x = g[g['channel'] == c]
        # windows with >= 3 sequences, or all of them when only two are left
        a = _aggregate(x) if x['sequence_time'].nunique() > 2 else x.groupby(
            'lam_center', as_index=False)['fwhm'].median().assign(
                lam_air=lambda d: d['lam_center'], name='w', dmu=0.0, ok=True,
                use_for_srf=True, blend=False)
        m[c] = srf.SRFModel.from_lines(c, _equal(a), scale_cov=True)
    return edinterp.delta_fwhm(m['E'], m['Ld'])


def window_dfwhm(g):
    w = g.pivot_table(index='sequence_time', columns=['channel', 'lam_center'], values='fwhm')
    d = (w['Ld'] - w['E']).median()
    return float(d[(d.index >= edinterp.DFWHM_BAND[0]) &
                   (d.index <= edinterp.DFWHM_BAND[1])].median())


def widths():
    f = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    f = f[f['in_table'].astype(bool) & f['ok'].astype(bool) & (f['fit'] == 'gauss') &
          f['channel'].isin(['E', 'Ld'])]
    assert (f['split'] == 'cal').all()
    rows = []
    for (inst, cal), g in f.groupby(['system_id', 'cal_period']):
        seqs = g['sequence_time'].unique()
        parts = [g[g['sequence_time'] != s] for s in seqs]
        c, w = [curve_dfwhm(p) for p in parts], [window_dfwhm(p) for p in parts]
        rows.append(dict(instrument=inst, cal_period=cal, n=len(seqs), dfwhm_curve=curve_dfwhm(g),
                         dfwhm_loo_min=min(c), dfwhm_loo_max=max(c), dfwhm_win=window_dfwhm(g),
                         dfwhm_win_lo=min(w), dfwhm_win_hi=max(w)))
    return pd.DataFrame(rows)


def scales():
    p = pd.read_parquet(L1A_SCALES)
    p = p[p['in_table'].astype(bool)]
    out = []
    for (inst, cal), h in p.groupby(['instrument', 'cal_period']):
        d = dict(instrument=inst, cal_period=cal)
        for c, g in h.groupby('channel'):
            for k, x in ENDS.items():
                v = g['shift'] + x * g['stretch']
                d.update({'%s_%s' % (c, k): v.median(), '%s_%s_sd' % (c, k): v.std(),
                          '%s_%s_err' % (c, k): 1.2533 * v.std() / np.sqrt(len(v))})
            d[c + '_fit_err'] = g['max_err'].median()
            d[c + '_frac_ok'] = g['ok'].mean()
        out.append(d)
    return pd.DataFrame(out)


def collect():
    k = ['instrument', 'cal_period']
    tab = pd.read_csv(TABLE_CAL)
    cmp_ = pd.read_csv(COMPARE)
    c = cmp_[(cmp_['channel'] == 'E') & (cmp_['l2_source'] == 'release2_l2b')]
    t = tab[tab['channel'] == 'E'][k + ['shape', 'shape_p', 'shape_source', 'shape_p_field',
                                        'delta_fwhm', 'delta_fwhm_err', 'lab_dfwhm', 'method',
                                        'method_lab', 'method_from']]
    t = t.merge(c[k + ['delta_fwhm_mad', 'l2_delta_fwhm']], on=k).merge(widths(), on=k)
    assert np.allclose(t['dfwhm_curve'], t['delta_fwhm'], atol=1e-5)
    for ch in ('E', 'Ld'):
        o = tab[tab['channel'] == ch][k + ['offset']].rename(columns={'offset': 'offset_' + ch})
        t = t.merge(o, on=k)
    st = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase0_stability.csv')).rename(
        columns={'system_id': 'instrument'})
    for ch in ('E', 'Ld', 'Lu'):
        s = st[st['channel'] == ch][k + ['max_std', 'anom_std']]
        t = t.merge(s.rename(columns={'max_std': 'std_' + ch, 'anom_std': 'anom_std_' + ch}), on=k)
    return t.drop(columns='dfwhm_curve').merge(scales(), on=k, validate='1:1')


def main():
    t = collect()
    t.to_csv(CSV, index=False, float_format='%.4f')
    pd.set_option('display.width', 240, 'display.max_columns', 60)
    s = t.assign(instrument=t['instrument'].str[-6:], cal_period=t['cal_period'].str[:7])
    k = ['instrument', 'cal_period']
    print('(a)\n' + s[k + ['n', 'delta_fwhm', 'delta_fwhm_err', 'dfwhm_loo_min', 'dfwhm_loo_max',
                           'delta_fwhm_mad', 'dfwhm_win', 'dfwhm_win_lo', 'dfwhm_win_hi',
                           'l2_delta_fwhm', 'lab_dfwhm', 'method', 'shape_p']]
          .round(3).to_string(index=False))
    print('(b)\n' + s[k + [c for c in s if 'std_' in c]].round(3).to_string(index=False))
    c = [x for x in s if x[:4] in ('E_39', 'E_87', 'Ld_3', 'Ld_8')]
    print('(c)\n' + s[k + ['offset_E', 'offset_Ld'] + c].round(3).to_string(index=False))
    print(s[k + ['E_fit_err', 'E_frac_ok', 'Ld_fit_err', 'Ld_frac_ok']].round(3)
          .to_string(index=False))
    for ch in ('E', 'Ld'):
        for e in ENDS:
            q = s.set_index(k)[['%s_%s%s' % (ch, e, x) for x in ('', '_err', '_sd')]]
            q.columns = ['v', 'err', 'sd']
            big = q[q['v'].abs() > 0.1]
            print('%s %s: median %+.3f, %+.3f to %+.3f; sd %.3f (%.3f-%.3f); beyond 0.1 nm: %s' % (
                ch, e, q['v'].median(), q['v'].min(), q['v'].max(), q['sd'].median(),
                q['sd'].min(), q['sd'].max(), ', '.join('%s %s at %.1f sigma' % (
                    i + (r['v'] / r['err'],)) for i, r in big.iterrows()) or 'none'))
    print('largest |offset|: E %.3f, Ld %.3f' % (s['offset_E'].abs().max(),
                                                 s['offset_Ld'].abs().max()))


if __name__ == '__main__':
    main()
