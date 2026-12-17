"""Add an instrument, or a new calibration of one, to the SRF table.

:class:`hypernet.snippets.interpolate_wav_srf.InterpolationWavSRF` looks an
instrument up in a table of spectral response functions (SRFs).  This module makes
the two rows (E and L channel) that an instrument needs, from its own L1A files::

    python -m hypernet.new_instrument /path/to/L1A/files --output my_srf_table.csv

The recipe is that of the shipped table.  For every clear sequence, the E spectrum and
the sky radiance are fitted in 10 nm windows with a solar spectrum (TSIS-1 HSRS) seen
through a Gaussian SRF, which gives the width and the wavelength offset in each window.
Then, per calibration:

- the median width of each window over the sequences, and a quadratic through them;
- the median shift and stretch of the wavelength scale, after removing the offsets
  common to all HYPSTARs (``wavescale_window_pattern.csv``);
- the method: ``srf`` if E is narrower than L by 0.15 nm or more, else ``linear``.

``docs/wiggles_interpolate.md`` is the guide.
``hypernet/wiggles/new_instrument_check.py`` rebuilds the rows of the shipped instruments
with this module and compares.
"""
import argparse
import os

import numpy as np
import pandas as pd

from hypernet import edinterp, srf, srfcal, srftable, whn_l1a, whn_srf

#: Fewest clear sequences that give a row; below the second number a warning is printed.
MIN_SEQUENCES, FEW_SEQUENCES = 3, 5
#: Warn if the width difference is within this many sigma of the 0.15 nm threshold.
NSIG_METHOD = 2.0
#: Name in the ``source`` column of the table.
SOURCE = 'new_instrument'
CHANNELS = ('E', 'Ld')
N_BOOT = 1000


def find_pairs(root):
    """The sequences under a directory that have both L1A files.

    Parameters
    ----------
    root : str
        Directory, searched with its subdirectories for ``HYPERNETS_*_L1A_IRR_*.nc`` and
        ``HYPERNETS_*_L1A_RAD_*.nc``.

    Returns
    -------
    list of tuple of (str, str)
        Paths of the irradiance and the radiance file of each sequence.  If a sequence was
        processed more than once, the latest processing is used.
    """
    t = whn_l1a.find_products(root)
    t = t[t['product'].isin(['L1A_IRR', 'L1A_RAD'])].sort_values('proc_time')
    t = t.drop_duplicates(['site', 'seq_time', 'product'], keep='last')
    p = t.pivot(index=['site', 'seq_time'], columns='product', values='path')
    p = p.reindex(columns=['L1A_IRR', 'L1A_RAD']).dropna()
    return [(a, b) for a, b in p.itertuples(index=False)]


def fit_sequence(irr, rad, shape_par=None, ref=None, pattern=None):
    """Fit the widths and wavelength offsets of one sequence.

    Parameters
    ----------
    irr : dict
        Output of :func:`hypernet.whn_l1a.load_l1a_irr`.
    rad : dict
        Output of :func:`hypernet.whn_l1a.load_l1a_rad`.
    shape_par : float, optional
        Exponent of a super-Gaussian E channel.  Default: Gaussian.
    ref : tuple of (numpy.ndarray, numpy.ndarray), optional
        Solar spectrum: wavelength (nm, air) and flux.  Default: TSIS-1 HSRS.
    pattern : dict of float to float, optional
        Offset common to all HYPSTARs, nm, per window centre, nm.  Default: the shipped one.

    Returns
    -------
    dict
        ``instrument``, ``cal_date_irr``, ``cal_date_rad``, ``sequence`` (str), ``sky``
        (str, see :func:`hypernet.whn_l1a.sky_class`), ``windows`` (pandas.DataFrame, one
        row per fit, channel and 10 nm window) and ``scales`` (dict of channel to the output
        of :func:`hypernet.srfcal.fit_wavelength_scale`).
    """
    ref = srfcal.default_reference() if ref is None else ref
    pattern = srfcal.load_window_pattern() if pattern is None else pattern
    i = whn_l1a.sky_index(irr, rad)
    a, b = irr['meta'], rad['meta']
    if a['system_id'] != b['system_id']:
        raise ValueError('the two files are from different instruments: %s, %s'
                         % (a['system_id'], b['system_id']))
    out = dict(instrument=a['system_id'], sequence=str(a['sequence_id']),
               cal_date_irr=str(a['instrument_calibration_date_irr'])[:10],
               cal_date_rad=str(b['instrument_calibration_date_rad'])[:10],
               sky=whn_l1a.sky_class(i['ld_ed_750'], i['ed_cv_750']), scales={})
    win = []
    spectra = whn_srf.channel_spectra(irr, rad)
    for ch in CHANNELS:
        w, scans = spectra[ch]
        y, err, _ = srf.scan_errors(scans, flatten_px=whn_srf.FLATTEN_PX)
        t = srf.fit_template_windows(w, y, ref[0], ref[1], err=err, veil=False)
        win.append(t.assign(channel=ch, fit='gauss'))
        m = srf.SRFModel.from_lines(ch, t, scale_cov=True)
        out['scales'][ch] = srfcal.fit_wavelength_scale(w, y, srf=m, ref=ref, err=err,
                                                        pattern=pattern)
        if ch == 'E' and shape_par is not None:
            t = srf.fit_template_windows(w, y, ref[0], ref[1], err=err, veil=False,
                                         shape='supergauss', shape_par=float(shape_par),
                                         fix_shape_par=True)
            win.append(t.assign(channel=ch, fit='shaped'))
    out['windows'] = pd.concat(win, ignore_index=True).assign(sequence=out['sequence'])
    return out


def _widths(windows, channel, fit):
    """Width of one channel, sequences x windows (nm), windows with at least
    :data:`MIN_SEQUENCES` values; the same for the offsets."""
    g = windows[(windows['channel'] == channel) & (windows['fit'] == fit) &
                windows['ok'].astype(bool)]
    f, d = (g.pivot_table(index='sequence', columns='lam_center', values=v)
            for v in ('fwhm', 'dlam'))
    keep = f.notna().sum() >= MIN_SEQUENCES
    return f.loc[:, keep], d.loc[:, keep]


def _model(windows, channel, fit, instrument, shape_par=None):
    """SRFModel through the median width of each window, all windows weighted alike."""
    f, d = _widths(windows, channel, fit)
    if f.shape[1] < srfcal.MIN_WINDOWS:
        raise ValueError('%s %s: only %d usable windows' % (instrument, channel, f.shape[1]))
    t = pd.DataFrame(dict(lam_air=f.columns.values.astype(float), fwhm=f.median().values,
                          fwhm_err=0.05, dmu=d.median().values, mu_err=0.05, ok=True,
                          use_for_srf=True, blend=False))
    kw = {} if fit == 'gauss' else dict(shape='supergauss', shape_par=float(shape_par))
    return srf.SRFModel.from_lines(channel, t, scale_cov=True, instrument=instrument, **kw)


def _dfwhm_err(windows, rng):
    """Bootstrap error of the width difference over the sequences, nm."""
    E, L = (_widths(windows, c, 'gauss')[0] for c in CHANNELS)
    L = L.reindex(E.index)
    lam = np.arange(edinterp.DFWHM_BAND[0], edinterp.DFWHM_BAND[1] + 0.5)

    def curve(w, i):
        v = w.values[i]
        k = np.isfinite(v).any(axis=0)
        return np.polyval(np.polyfit(w.columns.values[k].astype(float) - 630.0,
                                     np.nanmedian(v[:, k], axis=0), 2), lam - 630.0)
    n = len(E)
    return float(np.std([np.median(curve(L, i) - curve(E, i))
                         for i in (rng.integers(0, n, n) for _ in range(N_BOOT))]))


def build_rows(fits, shape_par=None, note=''):
    """The table rows of one instrument and calibration.

    Parameters
    ----------
    fits : list of dict
        Outputs of :func:`fit_sequence`, all from one instrument with the same calibration
        dates.  Sequences whose ``sky`` is not ``'clear'`` are left out.
    shape_par : float, optional
        The exponent given to :func:`fit_sequence`.
    note : str, optional
        Text for the ``note`` column.

    Returns
    -------
    pandas.DataFrame
        Two rows, ``channel`` ``'E'`` and ``'Ld'``, with the columns
        :mod:`hypernet.srftable` reads.

    Raises
    ------
    ValueError
        If the sequences mix instruments or calibrations, fewer than :data:`MIN_SEQUENCES`
        are clear, or too few windows could be fitted.
    """
    key = {(f['instrument'], f['cal_date_rad'], f['cal_date_irr']) for f in fits}
    if len(key) != 1:
        raise ValueError('one instrument and calibration at a time, got %s' % sorted(key))
    inst, rad, irr = key.pop()
    clear = [f for f in fits if f['sky'] == 'clear']
    if len(clear) < MIN_SEQUENCES:
        raise ValueError('%s: %d clear sequences of %d; at least %d are needed'
                         % (inst, len(clear), len(fits), MIN_SEQUENCES))
    win = pd.concat([f['windows'] for f in clear], ignore_index=True)
    gauss = {c: _model(win, c, 'gauss', inst) for c in CHANNELS}
    model = dict(gauss)
    if shape_par is not None:
        model['E'] = _model(win, 'E', 'shaped', inst, shape_par)
    common = dict(instrument=inst, cal_period='%s/%s' % (rad, irr), cal_date_rad=rad,
                  cal_date_irr=irr, source=SOURCE, provisional=False, e_grid='own',
                  n_sequences=len(clear), note=note,
                  delta_fwhm=edinterp.delta_fwhm(gauss['E'], gauss['Ld']),
                  delta_fwhm_shaped=edinterp.delta_fwhm(model['E'], model['Ld']),
                  delta_fwhm_err=_dfwhm_err(win, np.random.default_rng(10)),
                  method=edinterp.choose_method(gauss['E'], gauss['Ld']), method_from='data',
                  first_sequence=min(f['sequence'] for f in clear),
                  last_sequence=max(f['sequence'] for f in clear))
    rows = []
    for c in CHANNELS:
        m = model[c]
        r = dict(common, channel=c, valid_from=irr if c == 'E' else rad, lam_ref=m.lam_ref,
                 lam_scale=m.lam_scale, lam_min=m.lam_min, lam_max=m.lam_max,
                 chi2_nu=m.chi2_nu, offset=m.offset, offset_err=m.offset_err, shape=m.shape,
                 shape_p=m.shape_par, shape_source='' if m.shape == 'gauss' else 'user',
                 fwhm_550=float(m.fwhm(550.0)), fwhm_err_550=float(m.fwhm_err(550.0)),
                 fwhm_gauss_550=float(gauss[c].fwhm(550.0)))
        r.update({'c%d' % i: m.coeffs[i] for i in range(3)})
        r.update({'cov%d%d' % (i, j): m.cov[i, j] for i in range(3) for j in range(i, 3)})
        s = [f['scales'][c] for f in clear if np.isfinite(f['scales'][c]['shift'])]
        for k in ('shift', 'stretch'):
            v = np.array([x[k] for x in s])
            r['scale_' + k] = float(np.median(v))
            r['scale_%s_err' % k] = float(1.2533 * v.std(ddof=1) / np.sqrt(v.size))
        r['scale_n'] = len(s)
        r['scale_frac_ok'] = float(np.mean([x['ok'] for x in s]))
        rows.append(r)
    return pd.DataFrame(rows)


def warnings_for(rows):
    """What to look at before using new rows.

    Parameters
    ----------
    rows : pandas.DataFrame
        Output of :func:`build_rows`.

    Returns
    -------
    list of str
        One sentence per problem; empty if there is none.
    """
    r = rows.iloc[0]
    out = []
    if r['n_sequences'] < FEW_SEQUENCES:
        out.append('only %d clear sequences; add more if you can' % r['n_sequences'])
    if abs(r['delta_fwhm'] - edinterp.SRF_THRESHOLD) < NSIG_METHOD * r['delta_fwhm_err']:
        out.append('the width difference, %.2f +- %.2f nm, is too close to %.2f nm to be sure '
                   'of the method' % (r['delta_fwhm'], r['delta_fwhm_err'],
                                      edinterp.SRF_THRESHOLD))
    e = float(np.hypot(rows['scale_shift_err'], rows['scale_stretch_err']).max())
    if r['method'] == 'srf' and e > srfcal.MAX_SCALE_ERR:
        out.append('the wavelength scale is uncertain by %.3f nm (aim for %.2f or less)'
                   % (e, srfcal.MAX_SCALE_ERR))
    return out


def add_rows(rows, table=None):
    """Put new rows into an SRF table.

    Parameters
    ----------
    rows : pandas.DataFrame
        Output of :func:`build_rows`.
    table : pandas.DataFrame, optional
        Table to extend.  Default: the shipped one.  It is not changed.

    Returns
    -------
    pandas.DataFrame
        The extended table, for the ``table`` argument of ``InterpolationWavSRF.setup``.
        Rows of the same instrument, channel and calibration date are replaced.
    """
    t = srftable.load_srf_table() if table is None else table
    rows = rows.assign(valid_from=pd.to_datetime(rows['valid_from']))
    k = ['instrument', 'channel', 'valid_from']
    old = pd.MultiIndex.from_frame(t[k]).isin(pd.MultiIndex.from_frame(rows[k]))
    new = rows.reindex(columns=list(t.columns) + [c for c in rows if c not in t.columns])
    return pd.concat([t[~old].astype(object), new.astype(object)], ignore_index=True
                     ).infer_objects().sort_values(k, ignore_index=True)


def main(argv=None):
    """The command line (see the module docstring)."""
    ap = argparse.ArgumentParser(description='Add an instrument to the SRF table from L1A files')
    ap.add_argument('root', help='directory with the L1A_IRR and L1A_RAD files')
    ap.add_argument('--output', required=True, help='CSV file for the extended table')
    ap.add_argument('--instrument', help='use this system_id only, e.g. HYPSTAR_122304')
    ap.add_argument('--shape-par', type=float,
                    help='exponent of a super-Gaussian E channel (default: Gaussian)')
    a = ap.parse_args(argv)
    if os.path.exists(a.output) and os.path.samefile(a.output, srftable.table_path()):
        ap.error('write to a new file, not over the shipped table')
    groups = {}
    for p, q in find_pairs(a.root):
        f = fit_sequence(whn_l1a.load_l1a_irr(p), whn_l1a.load_l1a_rad(q), a.shape_par)
        if a.instrument in (None, f['instrument']):
            groups.setdefault((f['instrument'], f['cal_date_rad'], f['cal_date_irr']), []).append(f)
            print('%s  %s  sky %s' % (f['instrument'], f['sequence'], f['sky']))
    if not groups:
        ap.error('no sequence with both L1A files found')
    table, done = None, 0
    for k in sorted(groups):
        try:
            rows = build_rows(groups[k], a.shape_par)
        except ValueError as e:
            print('NOT ADDED: %s' % e)
            continue
        table, done = add_rows(rows, table), done + 1
        e, r = rows.iloc[0], rows.iloc[1]
        print('\n%s, calibrated %s (E) and %s (L), %d clear sequences'
              % (e['instrument'], e['cal_date_irr'], e['cal_date_rad'], e['n_sequences']))
        print('  width at 550 nm: E %.2f, L %.2f nm (Gaussian)'
              % (e['fwhm_gauss_550'], r['fwhm_gauss_550']))
        print('  L minus E, 400-680 nm: %.2f +- %.2f nm  ->  method %s'
              % (e['delta_fwhm'], e['delta_fwhm_err'], e['method']))
        for c, x in (('E', e), ('L', r)):
            print('  wavelength scale of %s: shift %+.3f +- %.3f, stretch %+.3f +- %.3f nm'
                  % (c, x['scale_shift'], x['scale_shift_err'], x['scale_stretch'],
                     x['scale_stretch_err']))
        for w in warnings_for(rows):
            print('  CHECK: ' + w)
    if done:
        table.to_csv(a.output, index=False, float_format='%.6g')
        print('\nwrote ' + a.output)
    return table


if __name__ == '__main__':
    main()
