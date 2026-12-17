"""O2-A and O2-B: linear or ``srf``?  (L1A prompts, task 19; Q&A Task 8, question 2.)

The rms of rho_w'' (h = 1 nm) in each band with ``srf`` relative to ``linear``, per sequence, on the
narrow-E instruments: the median, its 95 % bootstrap interval, the share of sequences that improve
and the worst tenth.  ``holdout_ship`` run (``cal``-half table), so ``test`` is a hold-out.

Output: ``hypernet/wiggles/final_o2.csv``.  Run from the repository root::

    python -m hypernet.wiggles.final_o2
"""
import os

import numpy as np
import pandas as pd

from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.final_metrics import SEQ, interval, path
from hypernet.wiggles.phase3_metrics import NARROW_E


def main():
    d = pd.read_parquet(path('holdout_ship'))
    d = d[(d['h'] == 1.0) & d['system_id'].isin(NARROW_E)].set_index(SEQ + ['method']).unstack()
    rng = np.random.default_rng(8)
    rows = []
    for (i, half), g in d.groupby(level=['system_id', 'split']):
        for b in ('O2A', 'O2B'):
            r = (g[('rms_' + b, 'srf')] / g[('rms_' + b, 'linear')]).astype(float).values
            m, lo, hi = interval(r, rng)
            rows.append(dict(system_id=i, half=half, band=b, n=r.size, ratio=m, lo=lo, hi=hi,
                             improved=np.mean(r < 1), q90=np.quantile(r, 0.9)))
    t = pd.DataFrame(rows)
    t.to_csv(os.path.join(WIGGLES_DIR, 'final_o2.csv'), index=False, float_format='%.4g')
    print(t.sort_values(['half', 'band']).round(3).to_string(index=False))


if __name__ == '__main__':
    main()
