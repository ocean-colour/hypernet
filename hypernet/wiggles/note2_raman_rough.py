"""Raman scattering in the water: a rough estimate of the structure it leaves at the solar
lines in rho_w (tech-note edits, prompt 5a; Kevin's comment 10).

Light Raman-scattered by water emerges at lambda from excitation about 3400 cm-1 higher in
wavenumber, through a band some 400 cm-1 wide (about 10 nm in emission at 500 nm).  So the
Raman part of Lw carries almost none of the solar line at lambda, while Ed does.  In
rho_w = Lw / Ed, the Raman part therefore rises inside each line:

    delta rho_w(lambda) = RF(lambda) * rho_w(lambda) * [q / smooth(q) - 1],
    q = S_X / E_X,

with ``E_X`` the model irradiance (``emod``) through the instrument's L response function,
``S`` the solar spectrum at the excitation wavenumbers spread by the Raman band (``S_X``
the same through the response function), ``smooth`` a Gaussian of sigma ``SMOOTH_NM``, and
``RF`` the Raman share of rho_w at the 10 nm scale.

- **RF** is taken as 1 % at 547 nm, falling linearly to 0.2 % at 412 nm and flat above
  547 nm, the shape of Westberry et al. (2013, Appl. Opt. 52, 5552): about 2 % at 412 nm
  and 11, 7 and 2 % at 547 nm in oligotrophic, mesotrophic and eutrophic water, up to ~25 %
  beyond 500 nm in the clearest water.  The structure is linear in RF, so the result is
  given per 1 % at 547 nm, and as the RF that would account for all the line excess left.
- **The Raman band**: four Gaussians in wavenumber shift (Walrafen 1967), with the
  centres, widths and weights used in HydroLight: ``RAMAN_BANDS``.  Variant ``single``:
  one Gaussian, 3400 cm-1, FWHM 400 cm-1.
- **Left out**: the spectral weight a_R(lambda_ex) / (K_d + kappa) across the band (smooth
  at the 1 nm scale), the atmosphere's lines at the excitation wavelengths (HSRS alone), the
  angular structure, CDOM and chlorophyll fluorescence, and the noise.

Per sequence of the ``test`` half (reproduced, as Table 4): rho_w is the ``srf`` result,
smoothed (Gaussian sigma ``SMOOTH_NM``); the line excess (1 nm, +-5 nm) of delta rho_w
with ``wiggle_metrics`` against the measured one after the correction (``srf``) and before
(``linear``), from ``phase3_metrics``.  Only medians are printed.  Output
``note2_raman_rough.csv`` (per site and instrument).  Run from the repository root::

    python -m hypernet.wiggles.note2_raman_rough
"""
import os

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate

from hypernet import edinterp, emod, refspec, srftable
from hypernet import wiggle_metrics as wm
from hypernet.srfcal import HALF, LAM0
from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.phase1_twin import L_RANGE
from hypernet.wiggles.phase3_metrics import METRICS
from hypernet.wiggles.phase3_recompute import MANIFEST, TABLE_CAL

#: (shift cm-1, FWHM cm-1, weight): Walrafen's four components as in HydroLight.
RAMAN_BANDS = ((3250.0, 210.0, 0.41), (3425.0, 175.0, 0.39), (3530.0, 140.0, 0.10),
               (3625.0, 140.0, 0.10))
SINGLE = ((3400.0, 400.0, 1.0),)
DNU = 0.5                                   # cm-1, grid of the convolution
SMOOTH_NM = 5.0                             # nm, sigma of the smooth parts
RF_NODES = ((412.0, 0.2), (547.0, 1.0))     # RF / RF(547 nm)
RF547 = 0.01
LITERATURE = dict(eutrophic=0.02, mesotrophic=0.07, oligotrophic=0.11, clearest=0.25)


def raman_source(bands=RAMAN_BANDS, lo=375.0, hi=720.0):
    """(lam, S): the solar spectrum at the excitation wavenumbers, spread by the Raman band,
    on emission wavelengths lo-hi nm (air), in photons per cm-1 (arbitrary units)."""
    smax = max(b[0] + 3 * b[1] for b in bands)
    smin = min(b[0] - 3 * b[1] for b in bands)
    lam_x, f = refspec.load_hsrs(1e7 / (1e7 / lo + smax) - 1.0, hi + 1.0, frame='air')
    nu = np.arange(1e7 / (hi + 0.5) + smin, 1e7 / lam_x[0] - 1.0, DNU)
    ph = np.interp(1e7 / nu, lam_x, f * lam_x ** 3)                # photons per cm-1
    s = np.arange(smin, smax, DNU)
    k = sum(w * np.exp(-0.5 * ((s - c) / (fw / 2.3548)) ** 2) for c, fw, w in bands)
    k /= k.sum()
    # S(nu_em) = sum_k E(nu_em + s_k) K_k (Stokes: nu_ex = nu_em + shift); with s_k = smin +
    # k dnu, out[j] = sum_k ph[j + k] K_k is S at nu_em = nu[j] - smin
    out = correlate(ph, k, mode='valid', method='fft')
    nu_em = nu[:out.size] - smin
    lam = 1e7 / nu_em[::-1]
    m = (lam >= lo) & (lam <= hi)
    return lam[m], out[::-1][m]


def rf_shape(lam):
    (x0, y0), (x1, y1) = RF_NODES
    return np.interp(lam, [x0, x1], [y0, y1])


def one(r, sources, table):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'nosc_srf'])
    d = d[(d['scan'] == -1) & d['wave'].between(*L_RANGE)]
    w, rho = d['wave'].values, d['nosc_srf'].values.astype(float)
    px = np.median(np.diff(w))
    lam = w + r['shift_Ld'] + r['stretch_Ld'] * (w - LAM0) / HALF
    srf = srftable.srf_for(r['system_id'], 'Ld', r['sequence_time'], table)
    ex = edinterp.model_on_grid(emod.emod_for(r['sza_l1a']), lam, srf)
    ok = np.isfinite(rho)
    rs = gaussian_filter1d(np.where(ok, rho, np.interp(w, w[ok], rho[ok])), SMOOTH_NM / px)
    g = wm.gate_masks(w)
    out = {}
    for name, (ls, s) in sources.items():
        inside = (lam > ls[0] + 3) & (lam < ls[-1] - 3)
        sx = np.full(w.size, np.nan)
        sx[inside] = edinterp.model_on_grid((ls, s), lam[inside], srf)
        q = sx / ex
        qi = np.where(np.isfinite(q), q, np.interp(w, w[np.isfinite(q)], q[np.isfinite(q)]))
        dq = q / gaussian_filter1d(qi, SMOOTH_NM / px) - 1.0
        drho = RF547 * rf_shape(w) * rs * dq
        d2 = wm.second_difference(w, drho, 1.0)
        a = np.isfinite(d2)
        _, _, out['excess_' + name] = wm.rms_in_out(d2, g['solar'] & a, g['away'] & a)
        for n in wm.SOLAR5:
            _, _, out['excess_%s_%s' % (name, n.replace(' ', '_'))] = wm.rms_in_out(
                d2, wm.line_mask(w, [n]) & a, g['away'] & a)
        out['depth_' + name] = float(np.nanmax(np.abs(dq[g['solar']])))
    return out


def main():
    man = pd.read_parquet(MANIFEST)
    man = man[man['reproduced'] & (man['split'] == 'test')]
    table = srftable.load_srf_table(TABLE_CAL)
    sources = {'walrafen': raman_source(), 'single': raman_source(SINGLE)}
    rows = [dict(site_code=r['site_code'], system_id=r['system_id'],
                 sequence_time=r['sequence_time'], **one(r, sources, table))
            for r in man.to_dict('records')]
    t = pd.DataFrame(rows)
    k = pd.read_parquet(METRICS)
    k = k[(k['h'] == 1.0) & (k['split'] == 'test')].pivot_table(
        index=['site_code', 'sequence_time'], columns='method', values='excess_solar')
    t = t.merge(k[['linear', 'srf']].rename(columns=lambda c: 'excess_' + c).reset_index(),
                on=['site_code', 'sequence_time'])
    t['rf_needed'] = RF547 * t['excess_srf'] / t['excess_walrafen']
    t['share_of_left'] = t['excess_walrafen'] / t['excess_srf']
    print('%d test sequences; median line-filling depth of q (max over the scored pixels): '
          '%.3f' % (len(t), t['depth_walrafen'].median()))
    print('single Gaussian band / four Gaussians, excess: median %.2f'
          % (t['excess_single'] / t['excess_walrafen']).median())
    cols = ['excess_walrafen', 'excess_srf', 'excess_linear', 'rf_needed', 'share_of_left'] + \
        ['excess_walrafen_%s' % n.replace(' ', '_') for n in wm.SOLAR5]
    s = t.groupby(['site_code', 'system_id'])[cols].median()
    s.insert(0, 'n', t.groupby(['site_code', 'system_id']).size())
    s.to_csv(os.path.join(WIGGLES_DIR, 'note2_raman_rough.csv'), float_format='%.4g')
    pd.set_option('display.width', 220)
    print('\nper 1 %% Raman share at 547 nm (excess in 1/nm2; rf_needed: share at 547 nm that '
          'would make all the excess left after the correction)')
    print(s[['n', 'excess_walrafen', 'excess_srf', 'excess_linear', 'rf_needed']].to_string(
        float_format=lambda x: '%.3g' % x))
    print('\nper line, per 1 %%:\n' + s[[c for c in cols if c.startswith('excess_walrafen_')]].to_string(
        float_format=lambda x: '%.2g' % x))
    print('\nliterature RF at 547 nm (Westberry et al. 2013): %s' % LITERATURE)


if __name__ == '__main__':
    main()
