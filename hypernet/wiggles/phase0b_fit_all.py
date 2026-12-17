"""SRF and wavelength-scale fits of every delivered L1A sequence (L1A prompts, task 3;
rewritten from Phase 0b task 10).

For every sequence of ``request_index.parquet`` with both L1A files, runs
:func:`hypernet.whn_srf.fit_sequence_full` on the mean E, Ld and Lu, each on its own
native grid:

- empirical line fits (``srf.fit_lines``);
- HSRS template fits (``srf.fit_template_windows``): E as a Gaussian, a
  super-Gaussian with p fixed at the lab median, and one with p free; Ld and Lu as a
  Gaussian, with p free, and as a Gaussian with the veil free;
- the wavelength scale (shift + stretch, ``srfcal.fit_wavelength_scale``) with the
  Gaussian widths held, without (``*_raw``) and with the common window pattern.  That
  pattern was built from Release 2 L2 spectra of both halves of the split; the
  per-window offsets are stored so that a new one needs no refit.

**Per-pixel error.**  The standard deviation over the scans of the sequence after each
scan is flattened by a 20-px running mean (``whn_srf.FLATTEN_PX``), which removes
changes of illumination between scans; divided by sqrt(n scans) for the mean spectrum,
undivided for one scan.  With n = 6 scans the error is itself noisy, and a perfect
model has a mean chi2_nu of (n-1)/(n-3) = 1.7, not 1.  It also carries no reference or
calibration error.  The errors of the fitted models are scaled by sqrt(chi2_nu).

The lab p is the lab median of the instrument's E channel at the lab epoch in force at
the IRR calibration date, for every instrument (also those that the SRF table treats as
Gaussian).

Outputs under ``$OS_COLOR/hypernet/wiggles/phase0/``, keyed by request row, instrument,
cal period, sequence and split:

- ``line_fits.parquet``      sequence x channel x line (empirical);
- ``template_fits.parquet``  sequence x channel x ``fit`` (gauss, sg_lab, sg_free, veil)
  x window;
- ``srf_models.parquet``     sequence x channel x ``method`` (empirical, template,
  template_sg_lab, template_sg_free, template_veil), FWHM(lambda) models;
- ``scale_fits.parquet``, ``scale_windows.parquet``  wavelength scale;
- ``scan_lines/scan_template/scan_models.parquet``  per scan, with ``--per-scan``
  (Gaussian, raw scale);
- ``fit_status.csv``         ok or the error message, per sequence.

A sequence that fails is logged there and does not stop the run.  With ``--limit`` or
``--seq`` the files get the suffix ``_partial``.  Run from the repository root::

    python -m hypernet.wiggles.phase0b_fit_all --per-scan [--workers N] [--limit N]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')  # one thread per worker

import argparse  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import pandas as pd  # noqa: E402

from hypernet import labcal, srfcal, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import OUT, PATTERN_L2  # noqa: E402

KEYS = ['row', 'priority', 'site_code', 'sequence_time', 'system_id', 'cal_period', 'split',
        'in_table', 'status', 'sky', 'ld_ed_750', 'ed_cv_750', 'sza_l1a', 'month', 'water_type']
FILES = {'lines': 'line_fits', 'template': 'template_fits', 'models': 'srf_models',
         'scale': 'scale_fits', 'scale_windows': 'scale_windows', 'scan_lines': 'scan_lines',
         'scan_template': 'scan_template', 'scan_models': 'scan_models'}
_STATE = {}


def sequences(index):
    """Delivered (requested or extra) sequences with both L1A files."""
    ok = index['status'].isin(['delivered', 'extra']) & \
        index['L1A_IRR'].notna() & index['L1A_RAD'].notna()
    return index[ok].reset_index(drop=True)


def lab_p(system_id, irr_date):
    """Lab median super-Gaussian exponent of E at the epoch in force at ``irr_date``."""
    ep, _ = labcal.physical_epoch(labcal._sn(system_id), irr_date)
    return labcal.lab_shape(system_id, 'E', ep)['p'], ep


def _init(per_scan):
    _STATE.update(ref=whn_srf.load_reference('air'), pattern=srfcal.load_window_pattern(PATTERN_L2),
                  per_scan=per_scan)


def fit_one(r):
    """All fits of one index row (a dict): ``(status row, {name: DataFrame})``."""
    if not _STATE:
        _init(False)
    keys = {k: r.get(k) for k in KEYS}
    keys['request_status'] = keys.pop('status')
    t0, res = time.time(), {}
    try:
        p, ep = lab_p(r['system_id'], r['cal_period'].split('/')[-1])
        out = whn_srf.fit_sequence_full(
            whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD']), p,
            ref=_STATE['ref'], pattern=_STATE['pattern'], per_scan=_STATE['per_scan'])
        res = {k: v.assign(p_lab=p, lab_epoch=ep, **keys) for k, v in out.items()}
        st = 'ok'
    except Exception as ex:
        st = '%s: %s' % (type(ex).__name__, ex)
        traceback.print_exc()
    return dict(keys, fit_status=st, seconds=round(time.time() - t0, 1)), res


def run(seqs, per_scan=False, workers=14):
    rows = seqs.to_dict('records')
    status, parts = [], {k: [] for k in FILES}
    with get_context('spawn').Pool(min(workers, len(rows)), _init, (per_scan,)) as pool:
        for i, (st, res) in enumerate(pool.imap(fit_one, rows), 1):
            status.append(st)
            for k, v in res.items():
                parts[k].append(v)
            if i % 20 == 0 or st['fit_status'] != 'ok':
                print('[%d/%d] %s %s: %s' % (i, len(rows), st['site_code'],
                                             st['sequence_time'], st['fit_status']), flush=True)
    return pd.DataFrame(status), {k: pd.concat(v, ignore_index=True)
                                  for k, v in parts.items() if v}


def summary(status, res):
    ok = status['fit_status'] == 'ok'
    print('\n%d sequences: %d ok, %d failed' % (len(status), ok.sum(), (~ok).sum()))
    t = res['template']
    print('\nTemplate windows: fraction ok, median chi2_nu, median p')
    print(t.groupby(['channel', 'fit']).agg(
        ok=('ok', 'mean'), chi2_nu=('chi2_nu', 'median'), p=('shape_par', 'median')).round(3))
    m = res['models']
    m = m[m['in_table'].astype(bool)] if m['in_table'].any() else m
    print('\nMedian FWHM (nm) at 600 nm over the clear `cal` sequences')
    print(m.pivot_table(index=['system_id', 'cal_period'], columns=['channel', 'method'],
                        values='fwhm_600', aggfunc='median').round(3).T.to_string())
    k = ['system_id', 'cal_period', 'channel']
    f = t[t['ok'] & t['in_table'].astype(bool) & (t['fit'] == 'sg_free')]
    print('\nFree p: quartiles over the windows of the clear `cal` sequences (E: lab p)')
    print(f.groupby(k).agg(q25=('shape_par', lambda v: v.quantile(.25)),
                           med=('shape_par', 'median'),
                           q75=('shape_par', lambda v: v.quantile(.75)),
                           p_lab=('p_lab', 'first')).unstack('channel')
          .drop(columns=[('p_lab', 'Ld'), ('p_lab', 'Lu')]).round(2).to_string())
    s = res['scale'][res['scale']['in_table'].astype(bool)]
    print('\nWavelength scale, clear `cal` medians (nm; stretch per 240 nm)')
    print(s.groupby(k)[['shift_raw', 'stretch_raw', 'shift', 'stretch', 'ok']]
          .agg({'shift_raw': 'median', 'stretch_raw': 'median', 'shift': 'median',
                'stretch': 'median', 'ok': 'mean'}).round(3).to_string())
    n = res['models'].groupby(['channel', 'method'])['fwhm_600'].apply(lambda v: v.isna().sum())
    print('\nmodels with no finite FWHM(600):', int(n.sum()))


def main(argv=None):
    ap = argparse.ArgumentParser(description='SRF fits of every L1A sequence')
    ap.add_argument('--per-scan', action='store_true', help='also fit every scan')
    ap.add_argument('--workers', type=int, default=14)
    ap.add_argument('--limit', type=int, default=None, help='first N sequences only')
    ap.add_argument('--seq', default=None, help='one sequence time only')
    ap.add_argument('--summary', action='store_true', help='only print the summary')
    a = ap.parse_args(argv)
    if a.summary:
        return summary(pd.read_csv(os.path.join(OUT, 'fit_status.csv')),
                       {k: pd.read_parquet(os.path.join(OUT, FILES[k] + '.parquet'))
                        for k in ('template', 'models', 'scale')})
    seqs = sequences(pd.read_parquet(os.path.join(OUT, 'request_index.parquet')))
    if a.seq:
        seqs = seqs[seqs['sequence_time'] == a.seq]
    seqs = seqs.head(a.limit) if a.limit else seqs
    tag = '_partial' if a.limit or a.seq else ''
    status, res = run(seqs, per_scan=a.per_scan, workers=a.workers)
    for k, v in res.items():
        v.to_parquet(os.path.join(OUT, FILES[k] + tag + '.parquet'))
    status.to_csv(os.path.join(OUT, 'fit_status%s.csv' % tag), index=False)
    if res:
        summary(status, res)
    print('wrote', OUT)


if __name__ == '__main__':
    main()
