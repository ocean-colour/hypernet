"""Sun or atmosphere?  Kevin Ruddick's comment 2 on the technical note (tech-note edits, prompt 2).

Model only: no delivered spectrum is read.  The instruments are the committed pixel grids
(``hypernet/data/hypstar_grids.npz``) and SRF table (``hypernet/data/srf_table.csv``).

**The predicted wiggle.**  As for Figure 3 of the note (``phase0b_budget``, H1 x H2): with
E_s the model irradiance seen through the SRF of channel s and I the linear interpolation
from the E grid to the L grid, the processor's rho_w is the true one times

    H = E_L(L grid) / I[E_E(E grid)].

For a spectrally flat target, rho_w'' / rho_w is the second difference of H (1 nm step,
``wiggle_metrics.second_difference``).  Its rms is taken in each region below.

**1. The split.**  The model is E = F0 x T (T: gases, direct and diffuse weighted as in
``emod.emod_for``).  "Sun alone" replaces T by a smooth curve, "atmosphere alone" F0 by a
smooth curve.  Smooth = Gaussian of :data:`SMOOTH_FWHM` nm in ln; 20 nm as a check.  The
three are run through the same H, and each part's rms is given as a share of the full one.
The shares need not add up to 1: the SRF acts on the product.

**2. NO2 and O2-O2.**  ``emod.build_emod(no2_column=...)`` for a clean and a polluted
column, and ``o4=True``.  Reported: the depth of the absorption in Ed (L SRF, 400-700 nm)
(peak to peak of E_L(with) / E_L(without), normalised to its median: the row
"Ed change 400-700 nm (%)", value in ``ratio``) and the change of the predicted wiggle, rms of [H(with) / H(without)]'' as a share of the
rms of H(without)''.  That ratio is also the error the correction makes if the model
leaves the absorber out.

**3. Path length.**  The same change for the diffuse air mass (1.0 to 3.0 against 1.66)
and the solar zenith angle (20 to 75 deg against 45).

Output: ``hypernet/wiggles/note2_sun_atmosphere.csv`` (committed).  Model files are cached
under ``$OS_COLOR/hypernet/wiggles/ref/emod`` and the cross-sections under
``$OS_COLOR/hypernet/ref/{no2,o4}``.

Run from the repository root: ``python -m hypernet.wiggles.note2_sun_atmosphere``.
"""
import os

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from hypernet import emod, srf, srftable, twin
from hypernet import wiggle_metrics as wm
from hypernet.wiggles import WIGGLES_DIR

OUT_CSV = os.path.join(WIGGLES_DIR, 'note2_sun_atmosphere.csv')
#: A date inside the calibration periods of both instruments.
DATE = '2025-06-01'
#: One instrument with a sharper E channel and one with E and L alike (same site, VEIT).
INSTRUMENTS = {'narrow E': 'HYPSTAR_122304', 'E ~ L': 'HYPSTAR_122305'}
SZA_REF, PWV = 45.0, 15.0
SMOOTH_FWHM = 10.0
#: NO2 vertical columns, molecules cm-2.  Clean: a stratospheric column alone; OMI and the
#: ground stations agree to 0.3e15, which is 13 %, so about 2-3e15 (Dirksen et al. 2011, JGR
#: 116, D08305).  Polluted: the annual-mean column over Tehran, the highest of any city in
#: the TROPOMI record, > 3e16 (Huber et al. 2026, ACP 26, 3783).
NO2_COLUMNS = {'clean': 3e15, 'polluted': 3e16}
DIFFUSE_AIRMASSES = (1.0, 1.3, 2.0, 2.5, 3.0)
SZAS = (20.0, 30.0, 60.0, 75.0)
#: Where the rms is taken: the gate's pixel sets and the gas bands (nm).
BANDS = {'O2 B': (684.0, 700.0), 'O2 A': (755.0, 775.0), 'H2O 720': (700.0, 745.0),
         'H2O 820': (785.0, 845.0), 'H2O 940': (925.0, 965.0)}
GRID_RANGE = (386.0, 994.0)


def regions(w):
    """Boolean masks on the L grid ``w``."""
    g = wm.gate_masks(w)
    use = ~wm.region_mask(w, wm.EXCLUDED, wm.PAD)
    out = {n: wm.line_mask(w, [n]) & use for n in wm.SOLAR5}
    out['five lines'] = g['solar']
    out['Ca H/K'] = g['cahk']
    out.update({k: wm.region_mask(w, [v]) for k, v in BANDS.items()})
    out['away from lines'] = g['away']
    out['400-900 nm, all'] = (w >= 400) & (w <= 900)
    return out


def instrument(name):
    sn = name.split('_')[1]
    g = twin.load_grids()
    gE, gL = g['grid_E_' + sn], g['grid_L_' + sn]
    keep = lambda x: x[(x >= GRID_RANGE[0]) & (x <= GRID_RANGE[1])]  # noqa: E731
    return dict(name=name, gE=keep(gE), gL=keep(gL), sE=srftable.srf_for(name, 'E', DATE),
                sL=srftable.srf_for(name, 'Ld', DATE))


def h_factor(lam, spec, ins):
    """H = E_L(L grid) / I[E_E(E grid)] on the L grid."""
    eL = srf.convolve_to_grid(lam, spec, ins['gL'], ins['sL'])
    eE = srf.convolve_to_grid(lam, spec, ins['gE'], ins['sE'])
    return eL / np.interp(ins['gL'], ins['gE'], eE)


def d2(ins, h):
    return wm.second_difference(ins['gL'], h, 1.0)


def rms_by_region(ins, x):
    return {k: wm.rms(x[m]) for k, m in regions(ins['gL']).items()}


def smooth(lam, y, fwhm):
    sig = fwhm / srf.FWHM_PER_SIGMA / (lam[1] - lam[0])
    return np.exp(gaussian_filter1d(np.log(np.clip(y, 1e-9, None)), sig, mode='nearest'))


def entry(sza=SZA_REF, **kw):
    return emod._model_entry(emod.build_emod(sza, pwv_mm=PWV, **kw), emod.DIFFUSE_FRACTION)


def split(e, ins, fwhm):
    lam, f0 = e['lam'], e['F0']
    fd = emod.DIFFUSE_FRACTION
    T = (1 - fd) * e['T_direct'] + fd * e['T_diffuse']
    parts = {'full': f0 * T, 'sun alone': f0 * smooth(lam, T, fwhm),
             'atmosphere alone': smooth(lam, f0, fwhm) * T}
    r = {k: rms_by_region(ins, d2(ins, h_factor(lam, s, ins))) for k, s in parts.items()}
    rows = []
    for part in ('sun alone', 'atmosphere alone'):
        for reg, v in r[part].items():
            rows.append(dict(study='split', case='%s, smooth %g nm' % (part, fwhm), region=reg,
                             rms=v, rms_ref=r['full'][reg], ratio=v / r['full'][reg]))
    for reg, v in r['full'].items():
        rows.append(dict(study='split', case='full model', region=reg, rms=v, rms_ref=v, ratio=1.0))
    return rows


def change(study, case, e_ref, e_alt, ins):
    """Rows: rms of [H(alt) / H(ref)]'' against rms of H(ref)'', and the depth in Ed."""
    h0, h1 = h_factor(e_ref['lam'], e_ref['E'], ins), h_factor(e_alt['lam'], e_alt['E'], ins)
    ref, dif = rms_by_region(ins, d2(ins, h0)), rms_by_region(ins, d2(ins, h1 / h0))
    rows = [dict(study=study, case=case, region=k, rms=dif[k], rms_ref=ref[k],
                 ratio=dif[k] / ref[k]) for k in ref]
    w = ins['gL']
    q = (srf.convolve_to_grid(e_alt['lam'], e_alt['E'], w, ins['sL']) /
         srf.convolve_to_grid(e_ref['lam'], e_ref['E'], w, ins['sL']))
    m = (w >= 400) & (w <= 700)
    qn = q / np.median(q[m])
    rows.append(dict(study=study, case=case, region='Ed change 400-700 nm (%)',
                     rms=np.nan, rms_ref=np.nan, ratio=100 * (qn[m].max() - qn[m].min())))
    return rows


def checks():
    """Printed: the two NO2 files where they meet, and the peak optical depths."""
    l, s = emod.no2_cross_section(frame='vac')
    (a, _), (b, _) = emod.NO2_FILES.items()
    A = np.loadtxt(os.path.join(emod.ref_dir('no2'), a))
    B = np.loadtxt(os.path.join(emod.ref_dir('no2'), b))
    ov = (A[:, 0] > 620) & (A[:, 0] < 660)
    ratio = np.interp(A[ov, 0], B[:, 0], B[:, 1]).mean() / A[ov, 1].mean()
    print('NO2 files, 620-660 nm: mean of the 595-1000 nm file / 238-667 nm file = %.3f' % ratio)
    for c, col in NO2_COLUMNS.items():
        m = (l > 400) & (l < 500)
        print('NO2 %s (%.0e cm-2): peak vertical tau 400-500 nm = %.4f' % (c, col, (s[m] * col).max()))
    lo, so = emod.o4_cross_section(frame='vac')
    n = emod.o4_column()
    print('O2-O2 column %.3g molec2 cm-5; peak vertical tau: %s' % (n, ', '.join(
        '%d nm %.4f' % (c, (so[(lo > c - 5) & (lo < c + 5)] * n).max()) for c in (477, 577, 630))))


def main():
    checks()
    e0 = entry()
    rows = []
    for cls, name in INSTRUMENTS.items():
        ins = instrument(name)
        r = []
        for fw in (SMOOTH_FWHM, 20.0):
            r += [x for x in split(e0, ins, fw) if fw == SMOOTH_FWHM or x['case'] != 'full model']
        for c, col in NO2_COLUMNS.items():
            r += change('no2', 'NO2 %s, %.0e cm-2' % (c, col), e0, entry(no2_column=col), ins)
        r += change('o4', 'O2-O2, %.3g cm-5' % emod.o4_column(), e0, entry(o4=True), ins)
        for md in DIFFUSE_AIRMASSES:
            r += change('diffuse airmass', 'diffuse air mass %.2f (ref 1.66)' % md, e0,
                        entry(diffuse_airmass=md), ins)
        for z in SZAS:
            r += change('sza', 'SZA %.0f (ref 45)' % z, e0, entry(sza=z), ins)
        rows += [dict(x, instrument=name, cls=cls) for x in r]
    t = pd.DataFrame(rows)[['cls', 'instrument', 'study', 'case', 'region', 'rms', 'rms_ref', 'ratio']]
    t.to_csv(OUT_CSV, index=False, float_format='%.5g')
    pd.set_option('display.width', 200)
    show = ['five lines', 'Ca H/K', 'O2 B', 'O2 A', 'H2O 720', 'H2O 820', 'H2O 940',
            'away from lines', '400-900 nm, all', 'Ed change 400-700 nm (%)']
    for cls in INSTRUMENTS:
        g = t[t['cls'] == cls]
        print('\n== %s (%s): ratio to the reference (split: share of the full wiggle)' % (
            cls, INSTRUMENTS[cls]))
        print(g.pivot_table(index='case', columns='region', values='ratio', sort=False)
              .reindex(columns=show).round(3).to_string())
        f = g[(g['case'] == 'full model')].set_index('region')['rms']
        print('full-model rms of rho_w\'\'/rho_w (1e-3 nm-2):',
              ', '.join('%s %.2f' % (k, 1e3 * f[k]) for k in show[:-1]))
    print('\nwrote', OUT_CSV)


if __name__ == '__main__':
    main()
