"""Does the lab wavelength calibration make the shared part of the window pattern?
(tech-note edits, prompt 4, second test.)

The processor's wavelengths are each instrument's lab polynomial, fitted to lamp lines.
Two instruments, 121222 and 121231 (epoch 2021_07), were calibrated with 19 lines (Hg, Ar,
Kr, Xe); the other five with 13 (Hg, Ar, Xe).  If the lab calibration made the part of
the window pattern that two independent solar references share (``note2_pattern_reference``),
the two Kr instruments should differ from the other five by about that much, and in the
way their lab residuals predict.

- Field pattern per instrument: offsets about each sequence's straight line, median over
  the clear ``cal`` sequences per (instrument, period, channel), periods averaged, then E
  and Ld averaged; windows from 420 nm (``note2_pattern_reference.WIN_LO``), against HSRS
  and against the IAG atlas.
- Statistic ``D``: rms over the windows of (mean of the Kr pair - mean of the other five),
  each detrended.  Its size by chance: the same for every pair of the seven instruments
  (21 splits).
- Lab prediction: the same difference of ``lab_v2_det`` (``lab_window_pattern.csv``: the
  lab polynomial residual, without Xe as "truth", about a straight line) and its
  correlation with ``D``.

Reads only ``$OS_COLOR/hypernet/wiggles/note2/pattern_reference_fits.parquet`` (derived
offsets) and committed CSVs.  Output ``note2_lamp_lines.csv`` (one row per split and
reference).  Run from the repository root::

    python -m hypernet.wiggles.note2_lamp_lines
"""
import itertools
import os

import numpy as np
import pandas as pd

from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles import l1a_window_pattern as lwp
from hypernet.wiggles import note2_pattern_reference as npr

KR = ('HYPSTAR_121222', 'HYPSTAR_121231')
REFS = ('hsrs', 'iag')


def instrument_patterns(f, v, win):
    """windows x instrument: E and Ld averaged, each detrended over ``win``."""
    p = lwp.group_patterns(f[f['channel'].isin(npr.CHANNELS)], v).loc[win]
    q = p.T.groupby(level='system_id').mean().T
    return q.apply(lambda c: pd.Series(lwp.detrend(c.index, c.values)[0], c.index))


def lab_patterns(win):
    t = pd.read_csv(os.path.join(WIGGLES_DIR, 'lab_window_pattern.csv'))
    t = t[t['channel'].isin(['E', 'Ld']) & t['lam_center'].isin(win)]
    q = t.pivot_table(index='lam_center', columns='instrument', values='lab_v2_det',
                      aggfunc='mean')
    return q.apply(lambda c: pd.Series(lwp.detrend(c.index, c.values)[0], c.index))


def split_diff(P, pair):
    a = P[list(pair)].mean(axis=1)
    b = P[[c for c in P if c not in pair]].mean(axis=1)
    d = a - b
    return pd.Series(lwp.detrend(d.index, d.values)[0], d.index)


def main():
    f = pd.read_parquet(npr.FITS)
    win = sorted(c for c in f['lam_center'].unique() if c > npr.WIN_LO)
    L = lab_patterns(win)
    rows = []
    for v in REFS:
        P = instrument_patterns(f, v, win)
        assert set(P.columns) == set(L.columns) and len(P.columns) == 7
        for pair in itertools.combinations(sorted(P.columns), 2):
            d, dl = split_diff(P, pair), split_diff(L, pair)
            rows.append(dict(reference=v, pair=' '.join(s[-6:] for s in pair),
                             kr=set(pair) == set(KR), D=lwp.rms(d), D_lab=lwp.rms(dl),
                             corr_lab=float(d.corr(dl)),
                             common=lwp.rms(lwp.common(lwp.group_patterns(
                                 f[f['channel'].isin(npr.CHANNELS)], v).loc[win]))))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(WIGGLES_DIR, 'note2_lamp_lines.csv'), index=False, float_format='%.4f')
    for v, g in t.groupby('reference'):
        k = g[g['kr']].iloc[0]
        print('%s: Kr pair against the other five D = %.3f nm (rank %d of %d; other splits '
              'median %.3f, range %.3f-%.3f); lab predicts %.3f nm, correlation %.2f; '
              'common pattern %.3f nm' % (
                  v, k['D'], int((g['D'] >= k['D']).sum()), len(g), g.loc[~g['kr'], 'D'].median(),
                  g['D'].min(), g['D'].max(), k['D_lab'], k['corr_lab'], k['common']))
    # the shared part (HSRS and IAG): the Kr difference seen by both references
    P = {v: instrument_patterns(f, v, win) for v in REFS}
    dh, di = (split_diff(P[v], KR) for v in REFS)
    dl = split_diff(L, KR)
    c = float(np.mean(dh * di))
    print('Kr difference: HSRS and IAG agree at %.2f; shared part %.3f nm rms; lab '
          'prediction %.3f nm, correlation with the shared mean %.2f'
          % (dh.corr(di), np.sqrt(max(c, 0)), lwp.rms(dl), (0.5 * (dh + di)).corr(dl)))
    # how much of the common pattern each instrument shares, by line set
    for v in REFS:
        com = P[v].median(axis=1)
        cc = P[v].corrwith(com)
        print('%s: correlation of each instrument with the median pattern: Kr %s; others %s'
              % (v, ', '.join('%.2f' % cc[s] for s in KR),
                 ', '.join('%.2f' % cc[s] for s in cc.index if s not in KR)))


if __name__ == '__main__':
    main()
