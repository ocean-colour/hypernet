"""Does ``hypernet.new_instrument`` reproduce the shipped SRF table? (L1A prompts, task 22)

Each instrument and calibration of the L1A delivery is treated as if it were new: its rows are
built from its L1A files alone and compared with ``srf_table.csv``.  Then, to say how many
sequences a new instrument needs, rows are built from random subsets of n clear sequences:
how often does the method come out as with all of them, and how far does the width difference
move?  Last, what a wrong E shape costs: the rows are built with a Gaussian E too, and Ed of a
model sky computed with both.

Writes ``new_instrument_check.csv``.  Prints summary numbers only.  Run from the repository
root::

    python -m hypernet.wiggles.new_instrument_check [--workers 12]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from hypernet import emod, new_instrument as ni, srftable, whn_l1a  # noqa: E402
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF  # noqa: E402
from hypernet.wiggles import DATA_DIR, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles.final_table import clear_sequences  # noqa: E402

CSV = os.path.join(WIGGLES_DIR, 'new_instrument_check.csv')
SIZES, N_DRAW = (3, 5, 8, 12), 200


def one(a):
    r, p = a
    return ni.fit_sequence(whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD']), p)


def ed_difference(inst, date, t1, t2):
    """rms and largest difference (%) of Ed with two tables, model sky, 400-680 nm."""
    g = np.load(os.path.join(DATA_DIR, 'hypstar_grids.npz'))
    wE, wL = (g['grid_%s_%s' % (c, inst[-6:])] for c in 'EL')
    wE, wL = wE[(wE > 385) & (wE < 990)], wL[(wL > 400) & (wL < 680)]
    E = emod.emod_on_grid(emod.emod_for(40.0), wE, srftable.srf_for(inst, 'E', date, t1))
    out = []
    for t in (t1, t2):
        mf = InterpolationWavSRF()
        mf.setup(40.0, 'w', wE, inst, date, table=t)
        out.append(mf.meas_function(wL, wE, E))
    d = 100 * (out[1] / out[0] - 1)
    return float(np.sqrt(np.mean(d ** 2))), float(np.abs(d).max())


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    ship = srftable.load_srf_table()
    q = clear_sequences()
    p = {(r['instrument'], r['cal_period']): r['shape_p'] for _, r in
         ship[ship['channel'] == 'E'].iterrows()}
    jobs = [(r, None if np.isnan(p[r['system_id'], r['cal_period']])
             else p[r['system_id'], r['cal_period']]) for r in q.to_dict('records')]
    with get_context('spawn').Pool(a.workers) as pool:
        fits = pool.map(one, jobs, chunksize=1)
    print('%d sequences; sky all clear: %s' % (len(fits), all(f['sky'] == 'clear' for f in fits)))
    rng, out = np.random.default_rng(22), []
    ni.N_BOOT, boot = 2, ni.N_BOOT                         # the subsets need no error
    for (inst, cal), g in q.groupby(['system_id', 'cal_period']):
        fs, par = [fits[i] for i in g.index], p[inst, cal]
        par = None if np.isnan(par) else par
        ni.N_BOOT = boot
        rows = ni.build_rows(fs, par)
        ni.N_BOOT = 2
        s = ship[(ship['instrument'] == inst) & (ship['cal_period'] == cal)].set_index('channel')
        n = rows.set_index('channel')
        lam = np.arange(400.0, 681.0)
        dm = {c: np.abs(srftable.model_from_row(n.reset_index().set_index(n.index).loc[c]).fwhm(lam)
                        - srftable.model_from_row(s.reset_index().set_index(s.index).loc[c]).fwhm(lam)
                        ).max() for c in ni.CHANNELS}
        r = dict(instrument=inst, cal_period=cal, n_sequences=len(fs), method=n['method']['E'],
                 same_method=n['method']['E'] == s['method']['E'],
                 delta_fwhm=n['delta_fwhm']['E'], delta_fwhm_err=n['delta_fwhm_err']['E'],
                 table_delta_fwhm=s['delta_fwhm']['E'], max_diff_fwhm_E=dm['E'],
                 max_diff_fwhm_L=dm['Ld'],
                 max_diff_scale=max(np.abs(n['scale_' + k] - s['scale_' + k]).max()
                                    for k in ('shift', 'stretch')),
                 n_warnings=len(ni.warnings_for(rows)))
        for m in SIZES:
            if len(fs) < m + 3:
                continue
            d, same = [], []
            for _ in range(N_DRAW):
                x = ni.build_rows([fs[i] for i in rng.choice(len(fs), m, replace=False)], par)
                d.append(x['delta_fwhm'][0] - r['delta_fwhm'])
                same.append(x['method'][0] == r['method'])
            r['sd_delta_fwhm_%d' % m], r['same_method_%d' % m] = np.std(d), np.mean(same)
        if par is not None:
            t2 = ni.add_rows(ni.build_rows(fs))            # Gaussian E
            r['gauss_rms_pct'], r['gauss_max_pct'] = ed_difference(
                inst, cal.split('/')[1] if cal.split('/')[1] > cal.split('/')[0]
                else cal.split('/')[0], ni.add_rows(rows), t2)
        out.append(r)
    t = pd.DataFrame(out)
    t.to_csv(CSV, index=False, float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    print(t.round(4).to_string())
    return t


if __name__ == '__main__':
    main()
