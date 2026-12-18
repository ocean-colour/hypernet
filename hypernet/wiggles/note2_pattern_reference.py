"""Is the common window pattern in the solar reference?  (tech-note edits, prompt 4.)

Appendix A of the technical note: fitted window by window against TSIS-1 HSRS, the
apparent wavelength of each 10 nm window is off by a pattern common to all instruments and
to E and Ld (0.12 nm rms; ``l1a_window_pattern.py``).  The leading candidate was the
reference itself.  This script repeats that window fit, on the same ``cal`` sequences and
with the same SRF widths, against a second solar spectrum whose line shapes do not come
from the Kitt Peak spectra that HSRS (and Kurucz 2005) are built on:

- ``iag``      the IAG solar flux atlas (Reiners et al. 2016): disk-integrated flux from
               the Goettingen Fourier transform spectrograph, 405-1065 nm, normalised to
               its continuum (``refspec.load_iag``);
- ``iag_env``  the same times the smooth envelope of HSRS (Gaussian, sigma ``ENV_NM``), so
               that only the line structure differs from HSRS.  A check only: the envelope
               takes in the atlas's own O2-B band and water lines (687 nm and up) and moves
               the 665 and 675 nm windows by 0.1-0.24 nm, so ``iag`` is the comparison;
- ``hsrs``, ``telluric``  as in ``l1a_window_pattern`` (they must reproduce its fits);
- ``telluric_o4``  ``telluric`` times O2-O2 absorption (``emod.o4_transmittance``), the
               last absorber the note left open.

Two synthetic checks need no measurement:

- ``ref_only``: the offsets that IAG (with the HSRS envelope) gives when it is itself
  fitted against HSRS, both through a Gaussian of 2.5 nm on a 0.49 nm grid: the part of the
  pattern that the difference of the two references makes;
- ``tell_shift``: the offsets that water vapour (20 mm slant) and O2 (air mass 1.5) make the
  same way.  Windows where it is under ``CLEAN`` nm are "clean"; the IAG atlas carries the
  telluric lines of Goettingen, so the references are compared there as well.

Windows below 410 nm are outside the atlas.  In 410-420 nm the references differ by
~0.6 nm in the core of H-delta, so the comparisons start at 420 nm and that window is
reported apart.  Only summaries are printed.  Outputs:
``$OS_COLOR/hypernet/wiggles/note2/pattern_reference_fits.parquet`` (per sequence) and, here,
``note2_pattern_reference.csv`` (per window), ``_instruments.csv`` and ``_summary.csv``.
Run from the repository root::

    python -m hypernet.wiggles.note2_pattern_reference [--refit] [--workers N]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.ndimage import gaussian_filter1d  # noqa: E402

from hypernet import emod, refspec, srf, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import l1a_window_pattern as lwp  # noqa: E402

NOTE2 = os.path.join(os.path.dirname(OUT), 'note2')
FITS = os.path.join(NOTE2, 'pattern_reference_fits.parquet')
VARIANTS = ('hsrs', 'telluric', 'telluric_o4', 'iag', 'iag_env')
CHANNELS = ('E', 'Ld')
IAG_LO = 406.0              # nm, lower end of the convolved atlas (it starts at 404.7)
WIN_FIT = 410.0             # nm, first window fitted against the atlas
WIN_LO = 420.0              # nm, first window compared: in 410-420 nm the two references
                            # differ in the core of H-delta (410.2 nm) by ~0.6 nm
STEP = 0.005                # nm, grid of the atlas
ENV_NM = 10.0               # nm, sigma of the envelope: the continuum only, not the
                            # blanketing at the scale of the SRF (3 nm moves windows ~0.06 nm)
CLEAN = 0.02                # nm, telluric offset below which a window is clean
_S = {}


def _init():
    lwp._init()
    _S.update(lwp._S)
    g, ia = refspec.load_iag(IAG_LO - 2.0, 900.0, step=STEP, frame='air')
    h = _S['hsrs']
    hs = emod._bin_average(h[0], h[1], g)
    s = ENV_NM / STEP
    env = gaussian_filter1d(hs, s) / gaussian_filter1d(ia, s)
    _S['iag'] = (g, ia)
    _S['iag_env'] = (g, ia * env)
    _S['t_o4'] = lambda am: emod.o4_transmittance(_S['lam'], am)


def fit_one(a):
    r, mods = a
    if not _S:
        _init()
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    am = float(emod.kasten_young_airmass(r['sza_l1a']))
    rows = []
    for ch, (w, sc) in whn_srf.channel_spectra(irr, rad).items():
        if ch not in CHANNELS:
            continue
        fw = lwp._fwhm_fn(mods[ch])
        y, e, _ = srf.scan_errors(sc, flatten_px=whn_srf.FLATTEN_PX)
        water = lwp.slant_water(w, y, fw)
        wat = water if np.isfinite(water) else 20.0
        m_gas = am if ch == 'E' else emod.DIFFUSE_AIRMASS
        tel = (_S['f'] * np.exp(-wat * _S['tau_w']) * np.exp(-m_gas * _S['tau_o2']) *
               _S['t_o3'](m_gas))
        R = {'hsrs': lwp.smooth_reference(_S['hsrs'], fw, 384.0, 890.0),
             'telluric': lwp.smooth_reference((_S['lam'], tel), fw, 384.0, 890.0),
             'telluric_o4': lwp.smooth_reference((_S['lam'], tel * _S['t_o4'](m_gas)), fw,
                                                 384.0, 890.0),
             'iag': lwp.smooth_reference(_S['iag'], fw, IAG_LO, 890.0),
             'iag_env': lwp.smooth_reference(_S['iag_env'], fw, IAG_LO, 890.0)}
        keys = {k: r[k] for k in ('row', 'site_code', 'sequence_time', 'system_id', 'cal_period',
                                  'in_table', 'sky', 'sza_l1a')}
        keys.update(channel=ch, airmass=am, water_mm=water)
        for v in VARIANTS:
            t = []
            for lo, hi in lwp.WINDOWS:
                if v.startswith('iag') and lo < WIN_FIT:
                    d = de = s = np.nan
                else:
                    m = (w >= lo) & (w <= hi) & np.isfinite(y) & np.isfinite(e) & (e > 0)
                    d, de, s = lwp.window_shift(w[m], y[m], e[m], R[v], 1)
                t.append(dict(lam_center=0.5 * (lo + hi), off=-d, off_err=de, rms=s))
            t = pd.DataFrame(t)
            ok = np.isfinite(t['off']) & np.isfinite(t['off_err'])
            t['resid'] = np.nan
            if ok.sum() >= 8:
                t.loc[ok, 'resid'] = lwp.detrend(t['lam_center'][ok], t['off'][ok])[0]
            rows.append(t.assign(variant=v, **keys))
    return pd.concat(rows)


def jobs():
    """The cal sequences of ``l1a_window_pattern.refit``, with their template SRF widths."""
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    s = pd.read_parquet(os.path.join(OUT, 'srf_models.parquet'))
    s = s[(s['method'] == 'template') & (s['split'] == 'cal')]
    seqs = s.drop_duplicates(['row', 'sequence_time'])[['row', 'sequence_time', 'split',
                                                        'in_table']]
    seqs = seqs.merge(idx.drop(columns=[c for c in ('split', 'in_table') if c in idx]),
                      on=['row', 'sequence_time'])
    out = []
    for r in seqs.to_dict('records'):
        g = s[(s['row'] == r['row']) & (s['sequence_time'] == r['sequence_time'])]
        out.append((r, {c: g[g['channel'] == c].iloc[0].to_dict() for c in lwp.CHANNELS}))
    return out


def refit(workers):
    os.makedirs(NOTE2, exist_ok=True)
    J = jobs()
    with get_context('spawn').Pool(workers, _init) as pool:
        out = pool.map(fit_one, J, chunksize=1)
    f = pd.concat(out, ignore_index=True)
    f.to_parquet(FITS)
    print('%d cal sequences fitted' % len(J))
    return f


# --- synthetic offsets (no measurement) ------------------------------------------------

def synthetic(fwhm=2.5, dx=0.49):
    """Per window: offsets of IAG (with envelope) and of HSRS x telluric, each fitted
    against HSRS as if measured, detrended like the data."""
    if not _S:
        _init()
    fw = lambda lam: fwhm  # noqa: E731
    H = lwp.smooth_reference(_S['hsrs'], fw, 384.0, 890.0)
    I = lwp.smooth_reference(_S['iag_env'], fw, IAG_LO, 890.0)
    tel = _S['f'] * np.exp(-20.0 * _S['tau_w']) * np.exp(-1.5 * _S['tau_o2'])
    T = lwp.smooth_reference((_S['lam'], tel), fw, 384.0, 890.0)
    O = lwp.smooth_reference((_S['lam'], _S['f'] * _S['t_o4'](1.5)), fw, 384.0, 890.0)
    rows = []
    for lo, hi in lwp.WINDOWS:
        x = np.arange(lo + dx / 2, hi, dx)
        o = {}
        for k, M in (('ref_only', I), ('tell_shift', T), ('o4_shift', O)):
            if k == 'ref_only' and lo < WIN_FIT:
                o[k] = np.nan
                continue
            y = M(x)
            o[k] = -lwp.window_shift(x, y, 1e-3 * y, H, 1)[0]
        rows.append(dict(lam_center=0.5 * (lo + hi), **o))
    t = pd.DataFrame(rows).set_index('lam_center')
    for k in t:
        ok = np.isfinite(t[k])
        t.loc[ok, k] = lwp.detrend(t.index[ok], t[k][ok])[0]
    return t


# --- analysis ---------------------------------------------------------------------------

def patterns(f, v, chans, win):
    """Common pattern (E and Ld as given) over the windows ``win``, and the group table."""
    p = lwp.group_patterns(f[f['channel'].isin(chans)], v).loc[win]
    return lwp.common(p), p


def per_instrument(f, win, a='hsrs', b='iag'):
    """Per instrument and channel (periods averaged): pattern rms against each reference and
    the correlation of the two."""
    rows = []
    P = {v: lwp.group_patterns(f, v).loc[win].T.groupby(level=['system_id', 'channel']).mean().T
         for v in (a, b)}
    for k in P[a]:
        x, y = P[a][k], P[b][k]
        x = pd.Series(lwp.detrend(x.index, x.values)[0], x.index)
        y = pd.Series(lwp.detrend(y.index, y.values)[0], y.index)
        rows.append(dict(system_id=k[0], channel=k[1], **{'rms_' + a: lwp.rms(x),
                                                          'rms_' + b: lwp.rms(y)},
                         corr=float(x.corr(y)), rms_diff=lwp.rms(x - y)))
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--refit', action='store_true')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    f = refit(a.workers) if a.refit or not os.path.exists(FITS) else pd.read_parquet(FITS)
    pd.set_option('display.width', 200)

    # 1. reproduction of the committed fits
    old = pd.read_parquet(lwp.FITS)
    for v in ('hsrs', 'telluric'):
        j = f[f['variant'] == v].merge(old[old['variant'] == v],
                                       on=['row', 'sequence_time', 'channel', 'lam_center'])
        d = (j['off_x'] - j['off_y']).abs().dropna()
        print('reproduction %-8s: %d windows, median |diff| %.2g nm, max %.2g nm'
              % (v, len(d), d.median(), d.max()))

    # 2. synthetic offsets, window classes
    syn = synthetic()
    win = [c for c in syn.index if c > WIN_LO]
    hd = WIN_FIT + 5.0
    for v in ('hsrs', 'iag', 'iag_env'):
        g = f[(f['variant'] == v) & (f['lam_center'] == hd) & f['in_table'].astype(bool)]
        print('%s, window %.0f nm: median offset (about each line) %+.3f nm' % (
            v, hd, g['resid'].median()))
    print('synthetic IAG - HSRS there: %+.3f nm' % syn.loc[hd, 'ref_only'])
    clean = [c for c in win if abs(syn.loc[c, 'tell_shift']) < CLEAN]
    ls = lwp.line_strength()
    strong = [c for c in win if ls[c] > lwp.STRONG]
    print('windows: %d with IAG; %d clean of telluric lines (|offset| < %.2f nm); %d strong'
          % (len(win), len(clean), CLEAN, len(strong)))
    print('synthetic rms (nm): IAG against HSRS %.3f (clean %.3f); telluric %.3f; O2-O2 %.3f'
          % (lwp.rms(syn.loc[win, 'ref_only']), lwp.rms(syn.loc[clean, 'ref_only']),
             lwp.rms(syn['tell_shift']), lwp.rms(syn['o4_shift'])))

    # 3. common patterns per reference
    com, rows = {}, []
    for v in VARIANTS:
        for chans, name in ((('E', 'Ld'), 'E+Ld'), (('E',), 'E'), (('Ld',), 'Ld')):
            c, p = patterns(f, v, chans, win)
            com[v, name] = c
            ch, _ = patterns(f, 'hsrs', chans, win)
            for sub, ww in (('all', win), ('clean', clean), ('strong', strong)):
                cc = pd.Series(lwp.detrend(ww, c[ww].values)[0], ww)
                hh = pd.Series(lwp.detrend(ww, ch[ww].values)[0], ww)
                rows.append(dict(variant=v, channels=name, windows=sub, n_windows=len(ww),
                                 n_groups=p.shape[1], rms_common=lwp.rms(cc),
                                 max_common=float(cc.abs().max()),
                                 rms_group=float(np.median([lwp.rms(p.loc[ww, k]) for k in p])),
                                 corr_groups=lwp.mean_corr(p.loc[ww]),
                                 corr_hsrs=float(cc.corr(hh)), rms_diff_hsrs=lwp.rms(cc - hh)))
    summ = pd.DataFrame(rows)
    summ.to_csv(os.path.join(WIGGLES_DIR, 'note2_pattern_reference_summary.csv'), index=False,
                float_format='%.4f')
    print('\n' + summ[summ['channels'] == 'E+Ld'].round(3).to_string(index=False))
    print('\n' + summ[(summ['channels'] != 'E+Ld') & (summ['windows'] == 'all')]
          .round(3).to_string(index=False))

    # 4. does the difference of the patterns follow the difference of the references?
    s = syn.loc[win, 'ref_only']
    for v in ('iag', 'iag_env'):
        d = com['hsrs', 'E+Ld'] - com[v, 'E+Ld']
        for sub, ww in (('all', win), ('clean', clean)):
            print('pattern(HSRS) - pattern(%s), %s windows, against the synthetic IAG-HSRS '
                  'offsets: corr %.2f, rms %.3f vs %.3f nm' % (
                      v, sub, d[ww].corr(s[ww]), lwp.rms(d[ww]), lwp.rms(s[ww])))
    # variance shared by the two patterns: cov(p_H, p_I) = var(common part) if the errors of
    # the two references are independent of each other and of the rest
    for sub, ww in (('all', win), ('clean', clean), ('strong', strong)):
        h = pd.Series(lwp.detrend(ww, com['hsrs', 'E+Ld'][ww].values)[0], ww)
        i = pd.Series(lwp.detrend(ww, com['iag', 'E+Ld'][ww].values)[0], ww)
        c = float(np.mean(h * i))
        print('%s windows: shared part %.3f nm rms; HSRS-only %.3f, IAG-only %.3f' % (
            sub, np.sqrt(max(c, 0)), np.sqrt(max(np.mean(h ** 2) - c, 0)),
            np.sqrt(max(np.mean(i ** 2) - c, 0))))

    # 5. per instrument
    ins = per_instrument(f, win)
    ins.to_csv(os.path.join(WIGGLES_DIR, 'note2_pattern_reference_instruments.csv'), index=False,
               float_format='%.4f')
    print('\nper instrument (all windows from %d nm)\n' % WIN_LO + ins.round(3).to_string(index=False))
    print('median: rms hsrs %.3f, iag %.3f, corr %.2f (range %.2f-%.2f)' % (
        ins['rms_hsrs'].median(), ins['rms_iag'].median(), ins['corr'].median(),
        ins['corr'].min(), ins['corr'].max()))

    tab = pd.DataFrame({'%s_%s' % k: v for k, v in com.items() if k[1] == 'E+Ld'})
    tab = tab.join(syn, how='outer').assign(clean=lambda t: t.index.isin(clean),
                               strong=lambda t: t.index.isin(strong))
    tab.index.name = 'lam_center'
    tab.to_csv(os.path.join(WIGGLES_DIR, 'note2_pattern_reference.csv'), float_format='%.4f')


if __name__ == '__main__':
    main()
