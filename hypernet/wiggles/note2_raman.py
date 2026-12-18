"""Raman scattering in the water: the fuller estimate (tech-note edits, prompt 5b).

For each test sequence the Raman part of the water-leaving radiance is computed with the
single-scattering model of Westberry et al. (2013, Appl. Opt. 52, 5552, eq. 7), the
sequence's own measured Ed, and a water model from its own reflectance.  It is then passed
through the same processing as the data: through the L response function, divided by the
corrected Ed (``ed_srf``), and scored with the line excess (1 nm, +-5 nm).

**Raman radiance.**  Just above the surface,

    Lw_R(lam) = t2/n2 * beta_R * a_R(lam_x) * E_x(lam) * B / (K_d(lam_x) + kappa(lam)),

- ``E_x``: the solar spectrum at the excitation wavenumbers spread by the Raman band
  (``note2_raman_rough.raman_source``: Walrafen's four Gaussians), as energy per nm at the
  emission wavelength (photons are conserved), scaled to the measured Ed with the smooth
  ratio of ``ed_srf`` to HSRS (held below 395 nm);
- ``a_R = 2.7e-4 (lam_x / 488)^-5.3`` m-1 (Bartlett et al. 1998, as in Westberry et al.),
  at the band centre lam_x (mean shift 3384 cm-1);
- ``beta_R``: the Raman phase function, 3/(16 pi) (1 + 3 r)/(1 + 2 r) [1 + (1 - r)/(1 + 3 r)
  cos^2 psi], depolarisation r = 0.17, psi = 180 deg - the refracted sun zenith;
- ``K_d = (a + b_b) / mu_d`` (mu_d the cosine of the refracted sun zenith) and
  ``kappa = (a + b_b) / mu_u``, ``mu_u = 0.5``;
- ``B = 1 + b_b(lam_x) / (mu_u (K_d + kappa)) + b_b(lam) / (2 mu_u kappa)``: the
  higher orders of Westberry et al., approximately;
- ``t2/n2 = 0.53``.

**Water model** (inputs per sequence): a and b_b from the sequence's smoothed reflectance
(``refl_srf``, Rrs = rho_w / pi) with QAA v6 (Lee et al. 2002; 2014 update), pure water from
the IOCCG (2018) absorption table and Zhang et al. (2009) scattering (via ``ocpy``),
salinity 35 (0 at Lake Garda), 20 degC.  Below the L range (392 nm) a - a_w is continued as
an exponential.

**Scores**, on the pixels of the five lines (gate G3):

- ``excess_raman`` against ``excess_srf`` (what is left after the correction) and
  ``excess_linear``;
- ``corr``: correlation of the Raman rho_w'' with the measured rho_w'' after the correction,
  pooled over an instrument's sequences;
- ``amp``: the factor on the Raman rho_w'' that fits the measured one best (1 = as modelled);
- ``share``: 1 - excess(measured - Raman)^2 / excess(measured)^2, the part of the squared
  excess left that the Raman term accounts for at its modelled size;
- ``share_fit``: the most the Raman shape can account for at any size: its least-squares
  projection on the line pixels over the squared excess (an upper bound: noise on those
  pixels projects too); ``rf547_fit``: the Raman share at 547 nm that fit implies.  A diagnostic: nothing is
  subtracted from the data product.

**Left out**: the Raman band's spectral weights other than a_R (the band is ~10 nm wide),
multiple scattering beyond the bracket, the angular structure and the sky's own Raman
(Ring) filling, the atmosphere's lines at the excitation wavelengths, CDOM and chlorophyll
fluorescence, and the error of QAA in turbid and dark water.

Only medians and pooled numbers are printed.  Output ``note2_raman.csv`` (per site and
instrument).  Run from the repository root::

    python -m hypernet.wiggles.note2_raman
"""
import os

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from hypernet import edinterp, refspec, srftable
from hypernet import wiggle_metrics as wm
from hypernet.srfcal import HALF, LAM0
from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles.note2_raman_rough import RAMAN_BANDS, raman_source
from hypernet.wiggles.phase1_twin import L_RANGE
from hypernet.wiggles.phase3_metrics import METRICS
from hypernet.wiggles.phase3_recompute import MANIFEST, TABLE_CAL

SHIFT = sum(c * w for c, _, w in RAMAN_BANDS) / sum(w for _, _, w in RAMAN_BANDS)
T2N2 = 0.53
DEPOL = 0.17
MU_U = 0.5
N_WATER = 1.34
SMOOTH_NM = 5.0
SALINITY = {'GAIT': 0.0}


# --- water ------------------------------------------------------------------------------

def pure_water(lam, salinity=35.0):
    """(a_w, b_bw) in m-1: IOCCG (2018) absorption, Zhang et al. (2009) scattering, 20 degC."""
    from ocpy.water.absorption import a_water
    from ocpy.water.scattering import betasw_ZHH2009
    lam = np.asarray(lam, float)
    aw = np.asarray(a_water(lam, data='IOCCG'), float)
    bw = np.asarray(betasw_ZHH2009(lam, 20.0, np.array([90.0]), salinity)[2], float).ravel()
    return aw, bw / 2.0


def qaa(lam, rrs_above, salinity=35.0):
    """QAA v6 (Lee et al. 2002, 2014 update): (a, b_b) in m-1 on ``lam`` from Rrs (sr-1)."""
    R = lambda x: float(np.interp(x, lam, rrs_above))  # noqa: E731
    sub = lambda r: r / (0.52 + 1.7 * r)               # noqa: E731
    g0, g1 = 0.089, 0.1245
    u = lambda r: (-g0 + np.sqrt(g0 ** 2 + 4 * g1 * r)) / (2 * g1)  # noqa: E731
    r443, r490, r555, r670 = (sub(R(x)) for x in (443.0, 490.0, 555.0, 670.0))
    if R(670.0) < 0.0015:
        l0 = 555.0
        chi = np.log10((r443 + r490) / (r555 + 5 * r670 / r490 * r670))
        aw0, bw0 = pure_water([l0], salinity)
        a0 = aw0[0] + 10 ** (-1.146 - 1.366 * chi - 0.469 * chi ** 2)
    else:
        l0 = 670.0
        aw0, bw0 = pure_water([l0], salinity)
        a0 = aw0[0] + 0.39 * (R(670.0) / (R(443.0) + R(490.0))) ** 1.14
    u0 = u(sub(R(l0)))
    bbp0 = max(u0 * a0 / (1 - u0) - bw0[0], 1e-5)
    eta = 2.0 * (1 - 1.2 * np.exp(-0.9 * r443 / r555))
    aw, bbw = pure_water(lam, salinity)
    bb = bbw + bbp0 * (l0 / lam) ** eta
    uu = u(sub(np.asarray(rrs_above, float)))
    a = np.maximum((1 - uu) * bb / uu, aw)
    return a, bb, l0


def extend(lam, a, aw_fn, lam_out, salinity):
    """a on ``lam_out``: a - a_w continued below ``lam`` as an exponential (slope from
    400-440 nm, 0.005-0.03 nm-1)."""
    aw_in, _ = aw_fn(lam, salinity)
    x = a - aw_in
    m = (lam > 400) & (lam < 440) & (x > 0)
    s = -np.polyfit(lam[m], np.log(x[m]), 1)[0] if m.sum() > 5 else 0.015
    s = float(np.clip(s, 0.005, 0.03))
    aw_out, bbw_out = aw_fn(lam_out, salinity)
    x0 = float(np.interp(lam[0] + 5, lam, x))
    xo = np.where(lam_out < lam[0] + 5, x0 * np.exp(-s * (lam_out - lam[0] - 5)),
                  np.interp(lam_out, lam, x))
    return aw_out + np.maximum(xo, 0.0), bbw_out


# --- one sequence -------------------------------------------------------------------------

def one(r, source, hsrs, table):
    d = pd.read_parquet(r['path'], columns=['scan', 'wave', 'ed_srf', 'nosc_srf', 'refl_srf'])
    d = d[(d['scan'] == -1) & d['wave'].between(*L_RANGE)]
    w = d['wave'].values
    ed, rho, refl = (d[k].values.astype(float) for k in ('ed_srf', 'nosc_srf', 'refl_srf'))
    px = np.median(np.diff(w))
    lam = w + r['shift_Ld'] + r['stretch_Ld'] * (w - LAM0) / HALF
    srf = srftable.srf_for(r['system_id'], 'Ld', r['sequence_time'], table)
    sal = SALINITY.get(r['site_code'], 35.0)

    def smooth(y):
        ok = np.isfinite(y)
        return gaussian_filter1d(np.where(ok, y, np.interp(w, w[ok], y[ok])), SMOOTH_NM / px)
    rrs = np.maximum(smooth(refl) / np.pi, 1e-6)
    a, bb, l0 = qaa(lam, rrs, sal)
    # the high-resolution emission grid of the source, inside the L range
    ls, S = source
    m = (ls > lam[0] + 3) & (ls < min(lam[-1], 715.0))
    ls, S = ls[m], S[m]
    lx = 1e7 / (1e7 / ls + SHIFT)
    a_em, bb_em = np.interp(ls, lam, a), np.interp(ls, lam, bb)
    a_ex, _ = extend(lam, a, pure_water, lx, sal)
    bbp_ex = np.interp(lx, lam, bb - pure_water(lam, sal)[1], left=np.nan)
    bbp_ex = np.where(np.isfinite(bbp_ex), bbp_ex, (bb - pure_water(lam, sal)[1])[0] *
                      (lam[0] / lx) ** 1.0)
    bb_ex = pure_water(lx, sal)[1] + bbp_ex
    th = np.arcsin(np.sin(np.radians(r['sza_l1a'])) / N_WATER)
    mu_d = np.cos(th)
    beta = 3 / (16 * np.pi) * (1 + 3 * DEPOL) / (1 + 2 * DEPOL) * (
        1 + (1 - DEPOL) / (1 + 3 * DEPOL) * np.cos(th) ** 2)
    kd, kap = (a_ex + bb_ex) / mu_d, (a_em + bb_em) / MU_U
    B = 1 + bb_ex / (MU_U * (kd + kap)) + bb_em / (2 * MU_U * kap)
    a_r = 2.7e-4 * (lx / 488.0) ** -5.3
    # measured Ed over HSRS, smooth, at the excitation wavelength (held below 395 nm)
    hx = edinterp.model_on_grid(hsrs, lam, srf)
    k = smooth(ed) / smooth(hx)
    kx = np.interp(np.maximum(lx, 395.0), lam, k)
    ex = S / ls ** 3 * kx                                  # W m-2 nm-1 at the surface
    lw_hr = T2N2 * beta * a_r * ex * B / (kd + kap)
    inside = (lam > ls[0] + 3) & (lam < ls[-1] - 3)
    lw = np.full(w.size, np.nan)
    lw[inside] = edinterp.model_on_grid((ls, lw_hr), lam[inside], srf)
    rho_r = np.pi * lw / ed
    g = wm.gate_masks(w)
    d2r, d2m = (wm.second_difference(w, y, 1.0) for y in (rho_r, rho))
    n_lines = int(np.sum(g['solar'] & ~np.isfinite(d2r)))
    assert n_lines == 0, 'Raman term missing on %d line pixels' % n_lines
    d2r = np.where(np.isfinite(d2r), d2r, 0.0)            # smooth beyond 715 nm
    sol, away = g['solar'], g['away']
    e_r = wm.rms_in_out(d2r, sol, away)[2]
    e_m = wm.rms_in_out(d2m, sol, away)[2]
    e_d = wm.rms_in_out(d2m - d2r, sol, away)[2]
    i547 = np.argmin(np.abs(w - 547.0))
    return dict(site_code=r['site_code'], system_id=r['system_id'],
                sequence_time=r['sequence_time'], qaa_l0=l0,
                a443=float(np.interp(443, lam, a)), bbp555=float(np.interp(555, lam, bb) -
                                                              pure_water([555.0], sal)[1][0]),
                rf547=float(smooth(rho_r)[i547] / smooth(rho)[i547]),
                excess_raman=e_r, excess_meas=e_m, excess_diff=e_d,
                s_mr=float(np.sum(d2m[sol] * d2r[sol])), s_rr=float(np.sum(d2r[sol] ** 2)),
                s_mm=float(np.sum(d2m[sol] ** 2)), n_sol=int(sol.sum()))


def main():
    man = pd.read_parquet(MANIFEST)
    man = man[man['reproduced'] & (man['split'] == 'test')]
    table = srftable.load_srf_table(TABLE_CAL)
    source = raman_source()
    hsrs = refspec.load_hsrs(360.0, 1000.0, frame='air')
    t = pd.DataFrame([one(r, source, hsrs, table) for r in man.to_dict('records')])
    k = pd.read_parquet(METRICS)
    k = k[(k['h'] == 1.0) & (k['split'] == 'test')].pivot_table(
        index=['site_code', 'sequence_time'], columns='method', values='excess_solar')
    t = t.merge(k[['linear', 'srf']].rename(columns=lambda c: 'excess_' + c).reset_index(),
                on=['site_code', 'sequence_time'])
    assert np.allclose(t['excess_meas'], t['excess_srf'], rtol=1e-6, atol=1e-12), \
        'the line excess of rho_w does not reproduce phase3_metrics'
    t['share'] = 1 - t['excess_diff'] ** 2 / t['excess_meas'] ** 2
    t['ratio'] = t['excess_raman'] / t['excess_srf']
    # the most the Raman shape can explain at any size: its least-squares projection on the
    # line pixels, as a share of the squared excess
    t['share_fit'] = np.minimum(t['s_mr'].clip(lower=0) ** 2 / t['s_rr'] / t['n_sol'] /
                                t['excess_meas'] ** 2, 1.0)
    t['rf547_fit'] = t['rf547'] * t['s_mr'] / t['s_rr']
    gk = ['site_code', 'system_id']
    G = t.groupby(gk)
    s = G[['a443', 'bbp555', 'rf547', 'excess_raman', 'excess_srf', 'excess_linear', 'ratio',
           'share', 'share_fit', 'rf547_fit']].median()
    s.insert(0, 'n', G.size())
    s.insert(1, 'qaa_670', G['qaa_l0'].apply(lambda v: int((v == 670).sum())))
    s['corr'] = G['s_mr'].sum() / np.sqrt(G['s_mm'].sum() * G['s_rr'].sum())
    s['amp'] = G['s_mr'].sum() / G['s_rr'].sum()
    s.to_csv(os.path.join(WIGGLES_DIR, 'note2_raman.csv'), float_format='%.4g')
    pd.set_option('display.width', 220)
    print('%d test sequences.  Medians per instrument; corr and amp pooled over its sequences.'
          % len(t))
    print(s.to_string(float_format=lambda x: '%.3g' % x))


if __name__ == '__main__':
    main()
