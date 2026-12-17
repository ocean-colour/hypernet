"""The change-over between ``srf`` and linear interpolation (L1A prompts, task 19).

A product that takes the water and O2 bands from linear interpolation and the rest from ``srf``
has a step in Ed wherever the two differ at the edge (Q&A Task 12, question 3).  This compares
ways to join them, on the recomputed rho_w of task 12 (narrow-E instruments, ``cal``-half table):

- ``step``: |Ed_srf / Ed_linear - 1| at the edge (%), weighted by how fast the share changes;
- ``extra``: the rms of rho_w'' (h = 1 nm) that the joint adds, within 5 nm of the edge,
  relative to the away-from-lines rms of ``linear``.  It is d2(joined) - [s d2(linear) + (1 - s)
  d2(srf)], s being the share of linear: structure that neither method has.

``hard`` is the rule used until task 18 (edges 684 and 890 nm, no blend); ``moved`` has the edges
of ``edinterp.LINEAR_WATER`` and ``LINEAR_O2``; ``blend`` and ``moved + blend`` add the taper.
The edges and the 3 nm were chosen on the ``cal`` half; ``test`` is the check.

Output: ``hypernet/wiggles/final_seam.csv`` (medians per edge, rule and half; ``worst`` is the
largest single sequence).  Run from the repository root::

    python -m hypernet.wiggles.final_seam
"""
import os

import numpy as np
import pandas as pd

from hypernet import edinterp
from hypernet import wiggle_metrics as wm
from hypernet.emod import WATER_REGIONS
from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.phase1_twin import L_RANGE
from hypernet.wiggles.phase3_metrics import NARROW_E
from hypernet.wiggles.phase3_recompute import MANIFEST

OLD = tuple(WATER_REGIONS) + wm.O2_REGIONS
NEW = edinterp.LINEAR_WATER + edinterp.LINEAR_O2
RULES = {'hard': (OLD, 0.0), 'moved': (NEW, 0.0), 'blend': (OLD, edinterp.BLEND_NM),
         'moved + blend': (NEW, edinterp.BLEND_NM), 'moved + blend 5': (NEW, 5.0)}
EDGES = {684: (684.0, 681.0), 745: (745.0,) * 2, 755: (755.0,) * 2, 775: (775.0,) * 2,
         785: (785.0,) * 2, 845: (845.0,) * 2, 890: (890.0, 888.0)}


def joint(wave, lin, srf, share, h=1.0):
    """rho_w'' that joining the two spectra adds to their weighted second differences."""
    d = [wm.second_difference(wave, x, h) for x in (1.0 / (share / lin + (1 - share) / srf), lin, srf)]
    return d[0] - (share * d[1] + (1 - share) * d[2])


def one(r):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'nosc_srf', 'nosc_linear_scaled',
                                            'nosc_linear'])
    d = d[(d['scan'] == -1) & d['wave'].between(*L_RANGE)]
    w = d['wave'].values
    s, l, l0 = (d['nosc_' + k].values.astype(float) for k in ('srf', 'linear_scaled', 'linear'))
    away = wm.rms(wm.second_difference(w, l0, 1.0)[wm.gate_masks(w)['away']])
    rows = []
    for rule, (reg, blend) in RULES.items():
        share = edinterp.linear_share(w, reg, blend)
        x = joint(w, l, s, share)
        for e, at in EDGES.items():
            at = at[reg is NEW]
            m = np.abs(w - at) <= 5.0
            g = np.abs(np.diff(share)) * m[1:]
            step = np.sum(g * np.abs(l / s - 1)[1:]) / g.sum() if g.sum() else 0.0
            rows.append(dict(system_id=r['system_id'], half=r['split'], rule=rule, edge=e,
                             step=100 * step, extra=wm.rms(x[m]) / away))
    return rows


def main():
    m = pd.read_parquet(MANIFEST)
    t = pd.DataFrame([x for r in m[m['system_id'].isin(NARROW_E)].to_dict('records')
                      for x in one(r)])
    s = t.groupby(['half', 'edge', 'rule'])[['step', 'extra']].median()
    s['worst'] = t.groupby(['half', 'edge', 'rule'])['extra'].max()
    s.reset_index().to_csv(os.path.join(WIGGLES_DIR, 'final_seam.csv'), index=False,
                           float_format='%.4g')
    pd.set_option('display.width', 200)
    for c in s:
        print('\n%s' % c)
        print(s[c].unstack('rule')[list(RULES)].round(3).to_string())
    return s


if __name__ == '__main__':
    main()
