"""Index of the L1A/L1C/L2A delivery, and the hold-out split (L1A prompts, task 1).

Run from the repository root::

    python -m hypernet.wiggles.phase0b_index

For every product file under ``$OS_COLOR/WATERHYPERNET/Wavelengths`` (all
subfolders; the delivery is ``wiggles_L1_L2A/``), groups the files into
sequences (site, sequence time), matches them to
``docs/wiggles_data_request.csv`` (site, ``sequence_time``, azimuth), and for
each delivered sequence reads the L1A files to check:

- the instrument (``system_id``) against the requested one;
- the calibration dates against the requested ``cal_dates_rad_irr``;
- Kevin's attribute bug: ``instrument_calibration_file_rad`` naming an IRR
  file;
- the SZA and the scan counts;
- the sky index ``ld_ed_750``, ``ed_cv_750`` and class ``sky`` from the L1A
  (no L2B fallback: every requested sequence was delivered).

**The hold-out** (:func:`assign_split`).  Within each request row the
delivered sequences are sorted by time and alternate ``cal``, ``test``,
``cal``, ...  Gate G3 is scored on ``test``; the SRF table, the E shape, the
scale fallbacks and the window pattern are built on ``cal``.  A delivered
sequence outside the request (the VEIT sample of 2026-06-04) has status
``extra`` and split ``none``: it is in neither half.

**The SRF-table set** (:func:`table_set`): the clear ``cal`` sequences of each
instrument x calibration period.  A group with fewer than ``MIN_CLEAR`` of
them also takes its ``cloudy`` ``cal`` sequences and is flagged; if it is still
short, the script says so and exits with status 1 after writing.

Outputs:

- ``$OS_COLOR/hypernet/wiggles/phase0/request_index.parquet``: one row per
  requested or extra sequence, with ``split``, ``in_table`` and
  ``table_flag``;
- ``hypernet/wiggles/phase0_delivery_summary.csv``: per request row, counts
  by priority, split and sky class;
- ``hypernet/wiggles/l1a_split.csv``: row, site, sequence_time, split, sky.

Only counts and summary statistics are printed.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

from hypernet import whn_l1a as wl
from hypernet.wiggles import OUT, REPO, WIGGLES_DIR

REQUEST = os.path.join(REPO, 'docs', 'wiggles_data_request.csv')
#: Water type per site (plan §5 / Setup #3 of wiggles_prompts.md).
WATER_TYPE = {'VEIT': 'clear', 'GAIT': 'clear', 'BEFR': 'dark', 'THFR': 'dark',
              'WRUK': 'dark', 'MAFR': 'turbid', 'LPAR': 'turbid', 'O1BE': 'turbid'}

#: Fewest clear ``cal`` sequences per instrument x cal period for the SRF table.
MIN_CLEAR = 3
SPLITS = ('cal', 'test')


def assign_split(idx):
    """``cal`` / ``test`` per requested sequence: alternate in time within each
    request row, starting with ``cal``; ``none`` for anything not both
    requested and delivered."""
    out = pd.Series('none', index=idx.index, dtype=object)
    d = idx[idx['status'] == 'delivered'].sort_values(['row', 'sequence_time'])
    out.loc[d.index] = np.where(d.groupby('row').cumcount() % 2 == 0, *SPLITS)
    return out


def table_set(idx, min_clear=MIN_CLEAR):
    """The sequences the ``cal``-half SRF table is built from.

    Returns ``(in_table, flag, groups)``: per-sequence Series, and one row per
    instrument x calibration period with the counts.  ``flag`` is ``''``,
    ``'cloudy_added'`` (fewer than ``min_clear`` clear ``cal`` sequences) or
    ``'too_few'`` (still short with the cloudy ones).
    """
    in_table = pd.Series(False, index=idx.index)
    flag = pd.Series('', index=idx.index, dtype=object)
    rows = []
    req = idx[idx['status'] == 'delivered']
    for (inst, cal), g in req.groupby(['system_id', 'cal_period']):
        c = g[g['split'] == 'cal']
        clear, cloudy = c.index[c['sky'] == 'clear'], c.index[c['sky'] == 'cloudy']
        use, f = clear, ''
        if len(clear) < min_clear:
            use = clear.union(cloudy)
            f = 'cloudy_added' if len(use) >= min_clear else 'too_few'
        in_table.loc[use] = True
        flag.loc[g.index] = f
        rows.append(dict(system_id=inst, cal_period=cal, rows=' + '.join(sorted(set(g['row']))),
                         n=len(g), n_cal=len(c), n_cal_clear=len(clear),
                         n_cal_cloudy=len(cloudy), n_table=len(use), flag=f,
                         sza_min=g.loc[use, 'sza_l1a'].min(), sza_max=g.loc[use, 'sza_l1a'].max()))
    return in_table, flag, pd.DataFrame(rows)


def l1a_checks(row):
    """Attributes and counts from the L1A files of one delivered sequence."""
    out = {}
    if isinstance(row.get('L1A_IRR'), str):
        irr = wl.load_l1a_irr(row['L1A_IRR'])
        m = irr['meta']
        out.update(system_id=m['system_id'], sequence_id=m['sequence_id'],
                   cal_date_irr=m['instrument_calibration_date_irr'],
                   cal_file_irr=m['instrument_calibration_file_irr'],
                   sza_l1a=float(np.nanmean(irr['sza'])), n_scans_irr=irr['n_scans'],
                   n_irr_px=irr['wave'].size, time_l1a=int(np.nanmean(irr['time'])))
    if isinstance(row.get('L1A_RAD'), str):
        rad = wl.load_l1a_rad(row['L1A_RAD'])
        m = rad['meta']
        f_rad = m['instrument_calibration_file_rad'] or ''
        out.update(system_id_rad=m['system_id'], cal_date_rad=m['instrument_calibration_date_rad'],
                   cal_file_rad=f_rad, cal_file_rad_bug='_IRR_' in f_rad,
                   n_scans_lu=rad['Lu']['n_scans'], n_scans_ld=rad['Ld']['n_scans'],
                   n_rad_px=rad['wave'].size)
    if isinstance(row.get('L1A_IRR'), str) and isinstance(row.get('L1A_RAD'), str):
        sk = wl.sky_index(irr=irr, rad=rad)            # task 8e: from the L1A
        out.update(ld_ed_750=sk['ld_ed_750'], ed_cv_750=sk['ed_cv_750'],
                   sky_source='L1A')
    return out


def build(root=None):
    request = pd.read_csv(REQUEST, dtype=str)
    products = wl.find_products(root)
    seqs = wl.sequence_table(products)
    idx = wl.match_request(seqs, request)
    checks = []
    for _, r in idx.iterrows():
        checks.append(l1a_checks(r) if r['status'] != 'missing' else {})
    idx = pd.concat([idx.reset_index(drop=True), pd.DataFrame(checks)], axis=1)
    # instrument and calibration consistency (requested rows only)
    idx['instrument_ok'] = np.where(idx['status'] == 'delivered',
                                    idx['instrument'] == idx.get('system_id'), None)
    cal_req = idx['cal_dates_rad_irr'].fillna('')
    cal_got = idx.get('cal_date_rad', pd.Series(index=idx.index, dtype=object)).fillna('') + '/' + \
        idx.get('cal_date_irr', pd.Series(index=idx.index, dtype=object)).fillna('')
    idx['cal_ok'] = np.where(idx['status'] == 'delivered', cal_req == cal_got, None)
    idx['cal_period'] = np.where(idx['status'] != 'missing', cal_got, cal_req)
    idx['water_type'] = idx['site_code'].map(WATER_TYPE)
    idx['month'] = idx['sequence_time'].str[4:6].astype(float)
    # task 8e: the computed sky class replaces the (blank) request column
    for c in ('ld_ed_750', 'ed_cv_750', 'sky_source'):
        if c not in idx:
            idx[c] = np.nan
    idx['sky'] = [wl.sky_class(a, b) for a, b in zip(idx['ld_ed_750'], idx['ed_cv_750'])]
    idx['split'] = assign_split(idx)
    idx['in_table'], idx['table_flag'], groups = table_set(idx)
    return idx, products, groups


def summarise(idx):
    rows = []
    req = idx[idx['status'] != 'extra']
    order = pd.unique(pd.read_csv(REQUEST, dtype=str)['row'])
    for row in order:
        g = req[req['row'] == row]
        prim = g[g['priority'] == 'primary']
        spare = g[g['priority'] == 'spare']
        n_pd = int((prim['status'] == 'delivered').sum())
        n_sd = int((spare['status'] == 'delivered').sum())
        d = g[g['status'] == 'delivered']
        rows.append(dict(
            row=row, site=g['site'].iloc[0], instrument=g['instrument'].iloc[0],
            optional=g['optional'].iloc[0], n_primary=len(prim), n_primary_delivered=n_pd,
            n_spare=len(spare), n_spare_delivered=n_sd,
            n_spare_substituted=min(n_sd, len(prim) - n_pd),
            n_usable=n_pd + min(n_sd, len(prim) - n_pd),
            n_complete=int(d['complete'].eq(True).sum()),
            n_instrument_mismatch=int((d['instrument_ok'] == False).sum()),  # noqa: E712
            n_cal_mismatch=int((d['cal_ok'] == False).sum()),  # noqa: E712
            n_azimuth_mismatch=int((d['azimuth_ok'] == False).sum()),  # noqa: E712
            n_cal_attr_bug=int(d.get('cal_file_rad_bug', pd.Series(dtype=bool)).eq(True).sum()),
            **{'n_' + s: int((d['split'] == s).sum()) for s in SPLITS},
            **{'n_' + k: int((d['sky'] == k).sum()) for k in wl.SKY_CLASSES},
            **{'n_%s_%s' % (s, k): int(((d['split'] == s) & (d['sky'] == k)).sum())
               for s in SPLITS for k in wl.SKY_CLASSES}))
    ex = idx[idx['status'] == 'extra']
    rows.append(dict(row='(unrequested)', site=','.join(sorted(ex['site_code'].dropna().unique())),
                     instrument=','.join(sorted(ex.get('system_id', pd.Series(dtype=str))
                                                .dropna().unique())),
                     n_primary_delivered=len(ex), n_complete=int(ex['complete'].eq(True).sum()),
                     n_cal_attr_bug=int(ex.get('cal_file_rad_bug', pd.Series(dtype=bool))
                                        .eq(True).sum())))
    out = pd.DataFrame(rows)
    for c in out.columns:                          # counts stay integers in the CSV
        if c.startswith('n_'):
            out[c] = out[c].astype('Int64')
    return out


def halves(idx):
    """How alike the two halves are, per request row: SZA, sky, and how many
    ``test`` sequences share a day with a ``cal`` one."""
    rows = []
    d = idx[idx['status'] == 'delivered'].assign(day=lambda x: x['sequence_time'].str[:8])
    for row, g in d.groupby('row'):
        c, t = g[g['split'] == 'cal'], g[g['split'] == 'test']
        rows.append(dict(row=row, n_cal=len(c), n_test=len(t),
                         sza_med_cal=c['sza_l1a'].median(), sza_med_test=t['sza_l1a'].median(),
                         clear_cal=(c['sky'] == 'clear').mean(),
                         clear_test=(t['sky'] == 'clear').mean(),
                         test_same_day_as_cal=int(t['day'].isin(c['day']).sum())))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--root', default=None, help='delivery root (default $OS_COLOR/...)')
    a = ap.parse_args(argv)
    os.makedirs(OUT, exist_ok=True)
    idx, products, groups = build(a.root)
    idx.to_parquet(os.path.join(OUT, 'request_index.parquet'))
    summ = summarise(idx)
    summ.to_csv(os.path.join(WIGGLES_DIR, 'phase0_delivery_summary.csv'), index=False)
    sp = idx[idx['status'] == 'delivered'].sort_values(['row', 'sequence_time'])
    sp[['row', 'site', 'sequence_time', 'split', 'sky']].to_csv(
        os.path.join(WIGGLES_DIR, 'l1a_split.csv'), index=False)
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    print('%d product files; %d delivered sequences; status counts: %s'
          % (len(products), int((idx['status'] != 'missing').sum()),
             idx['status'].value_counts().to_dict()))
    print(summ.to_string(index=False))
    ex = idx[idx['status'] == 'extra']
    if len(ex):
        print('\nunrequested sequences:')
        print(ex[['site_code', 'sequence_time', 'azimuth_delivered', 'system_id', 'cal_period',
                  'complete', 'cal_file_rad_bug', 'sza_l1a']].to_string(index=False))
    print('\nsplit (status delivered):',
          pd.crosstab(sp['split'], sp['sky'], margins=True).to_string(), sep='\n')
    print('\nSRF-table set per instrument x cal period (clear cal; minimum %d):' % MIN_CLEAR)
    print(groups.to_string(index=False, float_format='%.1f'))
    print('\nthe two halves:')
    print(halves(idx).to_string(index=False, float_format='%.2f'))
    print('\nwrote request_index.parquet, hypernet/wiggles/phase0_delivery_summary.csv '
          'and l1a_split.csv')
    if (groups['flag'] == 'too_few').any():
        print('STOP: too few clear or cloudy cal sequences in a group; ask JXP')
        sys.exit(1)


if __name__ == '__main__':
    main()
