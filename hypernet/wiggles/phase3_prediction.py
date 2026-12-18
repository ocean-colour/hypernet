"""Phase 3, the Phase 1 prediction for the pixels gate G3 scores (L1A prompts, task 13).

Run before any ``test`` sequence was scored (Q&A Setup #0b, question 1; Task 12, question 3).
The twin is that of ``phase1_prediction`` (25 scenes, 122304 grids and L SRF, E narrower by
dFWHM, scenarios ideal / noise / realistic), unchanged.  Only the pixels are new,
``wiggle_metrics.gate_masks``:

- ``solar``: within 5 nm of the G band, H beta, Mg b, Na D and H alpha, together;
- ``cahk``: Ca H/K, scored separately (from 393 nm: the twin's grid starts at 392);
- ``away``: 400-900 nm away from all ten lines;
- all without the water and O2 regions, widened by 2 nm.

Per scene and method: the observable excess sqrt(rms_line^2 - rms_away^2) of rho_w'', its
reduction relative to ``linear``, and rms_away relative to ``linear``.  Medians over scenes.

The gate's numbers (:func:`gate_table`) are the medians interpolated to each table row's
dFWHM (``srf_table_cal.csv``):

- gain: at least 3/4 of the ``realistic`` reduction;
- away from the lines: rms_away / rms_away(linear) between the ``realistic`` value less 0.05
  and 1.05.  Where the product is ``linear_scaled``, 1 is the predicted value.

Outputs: ``hypernet/wiggles/phase3_prediction.csv`` (medians) and
``phase3_prediction_gate.csv`` (per table row).  Run from the repository root:
``python -m hypernet.wiggles.phase3_prediction [--workers 12]``.
"""
import argparse
import os
from multiprocessing import Pool

import numpy as np
import pandas as pd

from hypernet import emod, srftable, twin
from hypernet import wiggle_metrics as wm
from hypernet.wiggles import DATA_DIR, WIGGLES_DIR
from hypernet.wiggles.phase1_prediction import METHODS, retrievals
from hypernet.wiggles.phase1_twin import HS

PREDICTION = os.path.join(WIGGLES_DIR, 'phase3_prediction.csv')
GATE = os.path.join(WIGGLES_DIR, 'phase3_prediction_gate.csv')
GAIN_FRACTION, AWAY_TOL = 0.75, 0.05
KEYS = ['scenario', 'dfwhm', 'h', 'method', 'line']


def line_sets(wave, half=wm.HALF):
    """{name: mask} for the scored sets and each solar line, and the away mask; ``half``:
    the half-width of the line windows, nm."""
    g = wm.gate_masks(wave, half)
    out = {'solar': g['solar'], 'cahk': g['cahk']}
    out.update({n: wm.line_mask(wave, [n], half) & g['solar'] for n in wm.SOLAR5})
    return out, g['away']


def run_scene(args):
    meta, wave, truth, _, gen = retrievals(*args)
    sets, away = line_sets(wave)
    rows = []
    for sc, d, rho in gen:
        for h in HS:
            t2 = wm.second_difference(wave, truth, h)
            d2 = {m: wm.second_difference(wave, rho[m], h) for m in METHODS}
            for n, msk in sets.items():
                lin = wm.rms_in_out(d2['linear'], msk, away)
                for m in METHODS:
                    a, b, e = wm.rms_in_out(d2[m], msk, away)
                    rows.append(dict(scene=meta['scene'], scenario=sc, dfwhm=d, h=h, method=m,
                                     line=n, rms_line=a, rms_away=b, excess=e,
                                     excess_true=wm.rms_in_out(t2, msk, away)[2],
                                     reduction=1 - e / lin[2] if lin[2] > 0 else np.nan,
                                     away_ratio=b / lin[1]))
    return rows


def at_dfwhm(pred, dfwhm, scenario, method, line, col, h=1.0):
    """``col`` of the median table, interpolated linearly to ``dfwhm`` (held at 0 below it)."""
    q = pred[(pred['scenario'] == scenario) & (pred['method'] == method) &
             (pred['line'] == line) & (pred['h'] == h)].sort_values('dfwhm')
    return float(np.interp(dfwhm, q['dfwhm'], q[col]))


def gate_table(pred, table):
    rows = []
    for r in table[table['channel'] == 'E'].to_dict('records'):
        d = dict(system_id=r['instrument'], cal_period=r['cal_period'], method=r['method'],
                 delta_fwhm=r['delta_fwhm'])
        for n in ('solar', 'cahk'):
            for sc in ('ideal', 'noise', 'realistic'):
                for m in ('ruddick2023', 'srf'):
                    d['%s_%s_%s' % (m, n, sc)] = at_dfwhm(pred, r['delta_fwhm'], sc, m, n,
                                                          'reduction')
        away = at_dfwhm(pred, r['delta_fwhm'], 'realistic', 'srf', 'solar', 'away_ratio')
        srf = r['method'] == 'srf'
        d.update(away_srf_realistic=away,
                 min_reduction=GAIN_FRACTION * d['srf_solar_realistic'] if srf else np.nan,
                 min_away=(away if srf else 1.0) - AWAY_TOL, max_away=1.0 + AWAY_TOL)
        rows.append(d)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description='the Phase 1 prediction for the pixels of gate G3')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    fields = twin.load_fields()
    for sza in sorted(set(float(x) for x in fields['sza'])):
        emod.build_emod(sza)
    with Pool(a.workers) as pool:
        parts = pool.map(run_scene, [(i, i) for i in range(len(fields['name']))])
    df = pd.DataFrame([r for p in parts for r in p])
    g = df.groupby(KEYS)
    pred = g[['rms_line', 'rms_away', 'excess', 'excess_true', 'reduction',
              'away_ratio']].median()
    pred['reduction_q25'] = g['reduction'].quantile(0.25)
    pred['reduction_q75'] = g['reduction'].quantile(0.75)
    pred['n'] = g['reduction'].count()
    pred = pred.reset_index()
    pred.to_csv(PREDICTION, index=False, float_format='%.4g')
    gate = gate_table(pred, srftable.load_srf_table(os.path.join(DATA_DIR, 'srf_table_cal.csv')))
    gate.to_csv(GATE, index=False, float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    q = pred[(pred['h'] == 1.0) & (pred['method'] != 'linear')]
    for col in ('reduction', 'away_ratio', 'n'):
        print('\n%s (h = 1 nm)' % col)
        print(q[q['line'].isin(['solar', 'cahk'])].pivot_table(
            index=['line', 'scenario', 'method'], columns='dfwhm', values=col).to_string(
                float_format='%.2f'))
    print(gate.round(3).T.to_string())
    # the cost of an uncorrected 0.05 nm shift on an E ~ L instrument, for linear_scaled
    z = pred[(pred['method'] == 'linear') & (pred['dfwhm'] == 0) & (pred['h'] == 1.0) &
             (pred['line'] == 'solar')].set_index('scenario')
    print('\nlinear, dFWHM 0, 0.05 nm shift removed: away ratio %.4f, excess ratio %.4f' % tuple(
        z.loc['noise', c] / z.loc['realistic', c] for c in ('rms_away', 'excess')))


if __name__ == '__main__':
    main()
