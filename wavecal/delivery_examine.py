"""First look at Kevin's L1A/L1C/L2A delivery (2026-11-09).

Run from the repository root::

    conda run -n ocean14 python wavecal/delivery_examine.py

Reads ``$OS_COLOR/WATERHYPERNET/Wavelengths/wiggles_L1_L2A/`` (``<SITE>/SEQ*/`` with one
L1A_IRR, L1A_RAD, L1C_ALL and L2A_REF file per sequence, plus
``manifest.csv``) and, per sequence, records

- the instrument (``system_id``), calibration dates/files and processor
  attributes;
- the E and L pixel counts and scan counts;
- the largest difference between the delivered E and L wavelength grids and
  the lab-polynomial grids of ``hypernet.labcal.grid_for`` (processor epoch
  first, then every other lab epoch of that instrument) -- the open G0 item
  "which E wavelengths did the processor use";
- the L1C ``irradiance`` against ``np.interp`` of the L1A E (400-900 nm);
- the sky index (``ld_ed_750``, ``ed_cv_750``, class).

Only summaries are printed.  The per-sequence table goes outside the repo, to
``$OS_COLOR/hypernet/wiggles/phase0/delivery_examine.csv``.
"""
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr

from hypernet import labcal
from hypernet import whn_l1a as wl

ROOT = os.path.join(os.environ['OS_COLOR'], 'WATERHYPERNET', 'Wavelengths',
                    'wiggles_L1_L2A')
OUT = os.path.join(os.environ['OS_COLOR'], 'hypernet', 'wiggles', 'phase0')


def grid_match(wave, instrument, channel):
    """Best-matching lab epoch for a delivered grid.

    Returns (processor-epoch max |diff| or NaN if the length differs,
    best epoch, its max |diff|, n_px of the processor-epoch grid).
    """
    sn = labcal._sn(instrument)
    tab = labcal.load_wl_coefs()
    eps = sorted(tab.loc[tab['sn'].astype(str) == sn, 'epoch'].unique())
    proc = labcal.PROCESSOR_EPOCH[sn]['epoch']
    res = {}
    for ep in eps:
        g = labcal.grid_for(sn, channel, None if ep == proc else ep)
        res[ep] = float(np.max(np.abs(g - wave))) if g.size == wave.size else np.nan
    n_proc = labcal.grid_for(sn, channel).size
    good = {k: v for k, v in res.items() if np.isfinite(v)}
    best = min(good, key=good.get) if good else ''
    return res.get(proc, np.nan), best, good.get(best, np.nan), n_proc


def one(row):
    d = os.path.join(ROOT, row['site'], row['seq_dir'])
    p = {k: os.path.join(d, row[k]) for k in wl.PRODUCTS}
    irr = wl.load_l1a_irr(p['L1A_IRR'])
    rad = wl.load_l1a_rad(p['L1A_RAD'])
    l1c = wl.load_l1c(p['L1C_ALL'])
    m = irr['meta']
    out = dict(row=row['row'], priority=row['priority'], site=row['site'],
               sequence_time=row['sequence_time'], system_id=m.get('system_id'),
               cal_date_irr=m.get('instrument_calibration_date_irr'),
               cal_file_irr=m.get('instrument_calibration_file_irr'),
               cal_file_rad=rad['meta'].get('instrument_calibration_file_rad'),
               n_E=irr['wave'].size, n_L=rad['wave'].size,
               n_scan_E=irr['n_scans'], n_Lu=rad['Lu']['n_scans'],
               n_Ld=rad['Ld']['n_scans'], n_l1c=l1c['n'],
               sza=float(np.nanmean(irr['sza'])),
               bandwidth_E=float(np.nanmedian(irr['bandwidth'])))
    inst = str(out['system_id'])
    for ch, wave in (('E', irr['wave']), ('L', rad['wave'])):
        try:
            dp, best, db, n_proc = grid_match(wave, inst, ch)
        except Exception as exc:  # unknown instrument etc.
            dp, best, db, n_proc = np.nan, 'ERR:%s' % type(exc).__name__, np.nan, -1
        out.update({'d%s_proc' % ch: dp, 'best_%s' % ch: best,
                    'd%s_best' % ch: db, 'n%s_lab' % ch: n_proc})
    try:
        chk = wl.check_against_l1c(irr, rad, l1c)
        out.update(l1c_E=chk['E'], l1c_Lu=chk['Lu'], l1c_Ld=chk['Ld'])
    except Exception as exc:
        out.update(l1c_err=type(exc).__name__)
    try:
        sk = wl.sky_index(irr=irr, rad=rad)
        out.update(ld_ed_750=sk['ld_ed_750'], ed_cv_750=sk['ed_cv_750'],
                   sky=wl.sky_class(sk['ld_ed_750'], sk['ed_cv_750']))
    except Exception as exc:
        out.update(sky_err=type(exc).__name__)
    return out


def inventory():
    """Variable and attribute names of each product (first VEIT sequence)."""
    d = sorted(glob.glob(os.path.join(ROOT, 'VEIT', 'SEQ*')))[0]
    for f in sorted(os.listdir(d)):
        ds = xr.open_dataset(os.path.join(d, f))
        print('\n==', f.split('_')[3] + '_' + f.split('_')[4])
        print(' dims:', dict(ds.sizes))
        print(' vars:', ', '.join(sorted(ds.variables)))
        print(' attrs:', ', '.join(sorted(ds.attrs)))
        for a in ('processor_version', 'product_version', 'processing_level', 'history',
                  'source', 'references', 'system_model', 'instrument_calibration_file_rad',
                  'instrument_calibration_file_irr'):
            if a in ds.attrs:
                print('   %s = %s' % (a, str(ds.attrs[a])[:150]))
        ds.close()


def main():
    man = pd.read_csv(os.path.join(ROOT, 'manifest.csv'), dtype=str)
    inventory()
    rows = []
    for _, r in man.iterrows():
        try:
            rows.append(one(r))
        except Exception as exc:
            rows.append(dict(row=r['row'], site=r['site'], sequence_time=r['sequence_time'],
                             fail='%s: %s' % (type(exc).__name__, str(exc)[:80])))
    df = pd.DataFrame(rows)
    os.makedirs(OUT, exist_ok=True)
    df.to_csv(os.path.join(OUT, 'delivery_examine.csv'), index=False)
    pd.set_option('display.width', 250, 'display.max_columns', 40, 'display.max_rows', 100)
    if 'fail' in df:
        print('\nFAILED:', df['fail'].notna().sum())
        print(df.loc[df['fail'].notna(), ['row', 'sequence_time', 'fail']].to_string())
    ok = df[df['system_id'].notna()].copy()
    ok['year'] = ok['sequence_time'].str[:4]
    print('\n-- sequences per request row / instrument / cal date')
    print(ok.groupby(['row', 'system_id', 'cal_date_irr']).agg(
        n=('site', 'size'), prim=('priority', lambda s: (s == 'primary').sum()),
        sza_min=('sza', 'min'), sza_max=('sza', 'max'),
        n_E=('n_E', 'first'), n_L=('n_L', 'first')).round(1).to_string())
    print('\n-- grids vs lab polynomials (nm): processor epoch, and best epoch')
    print(ok.groupby(['system_id', 'cal_date_irr']).agg(
        n=('site', 'size'), n_E=('n_E', 'first'), nE_lab=('nE_lab', 'first'),
        dE_proc=('dE_proc', 'max'), best_E=('best_E', lambda s: '/'.join(sorted(set(s)))),
        dE_best=('dE_best', 'max'), n_L=('n_L', 'first'), nL_lab=('nL_lab', 'first'),
        dL_proc=('dL_proc', 'max'), best_L=('best_L', lambda s: '/'.join(sorted(set(s)))),
        dL_best=('dL_best', 'max')).to_string())
    print('\n-- L1C vs L1A (max relative difference, 400-900 nm): quantiles')
    cols = [c for c in ('l1c_E', 'l1c_Lu', 'l1c_Ld') if c in ok]
    print(ok[cols].quantile([0.5, 0.9, 1.0]).to_string())
    if 'l1c_err' in ok:
        print('l1c check errors:', ok['l1c_err'].value_counts().to_dict())
    print('\n-- scan counts (E / Lu / Ld / L1C)')
    print(ok.groupby(['n_scan_E', 'n_Lu', 'n_Ld', 'n_l1c']).size().to_string())
    print('\n-- sky classes per instrument')
    if 'sky' in ok:
        print(pd.crosstab(ok['system_id'], ok['sky']).to_string())
        print('ed_cv_750 quantiles (%):',
              (100 * ok['ed_cv_750']).quantile([0.5, 0.9, 1.0]).round(2).to_dict())
    print('\n-- cal files named')
    print(ok.groupby(['system_id', 'cal_file_irr', 'cal_file_rad']).size().to_string())
    print('\nbandwidth_E values:', sorted(ok['bandwidth_E'].round(3).unique()))


if __name__ == '__main__':
    main()
