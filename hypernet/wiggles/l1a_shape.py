"""The shape of the E SRF, and what O2-A says about the model (L1A prompts task 8).

Clear ``cal`` sequences only.  No rho_w is computed or read here.

**Part 1: the shape rule** (Setup #0 Q&A 2, fixed before the data were examined).  In each
10 nm solar window (the O2 and water bands are not among them) the native spectrum is
fitted with HSRS seen through a super-Gaussian of exponent p (2 = Gaussian, larger =
flatter top).  Width, shift and a linear baseline are free in every window; p is shared.
Per instrument x calibration period:

- chi2 is profiled on a grid of p and summed over windows and sequences; the minimum is
  the field p;
- its 95 % interval is a bootstrap over both windows and sequences (``N_BOOT``);
- Gaussian if the interval holds 2; the lab p if it holds the lab p but not 2; both: the
  data cannot decide, lab p and a flag; neither: the field p.

**First the same rule on synthetic E** at the real grids, widths and noise, made with p = 2
and with the lab p: (``noise``) noise only; (``misfit``) with the 0.4 % residual common to
the Ld spectra of task 7 multiplied in, since the real chi2 is ruled by such misfit.

**Controls on real spectra**, where the answer is known: Ld of every instrument (lab p
2.0-2.1) and E of the other instruments.

**Sensitivity** (reported, not used by the rule): water vapour, O2 and O3 in the reference;
each window's chi2 divided by its own minimum; leaving out 390-400 nm (Ca H/K).

The old rule (Gaussian unless median chi2_sg / chi2_g < 0.5) is reported alongside.

**Part 2: O2-A and O2-B** (Setup #0 Q&A 3, #0b Q&A 2).  On E's own grid, with the exact SZA,
the sequence's own water vapour and wavelength scale:

- observed structure O = E / Emod_E about a straight line over the band, Emod_E through the
  chosen shape with the group's width;
- the structure an SRF error would leave, from the model: S_shape = Emod_E with the other
  shape(s) over the chosen one, and S_width = the width raised by its error;
- rms O / rms S against air mass, as a log, pooled over the groups with a mean each.  A
  drift beyond 3 sigma for either S points at the model; a constant ratio at the SRF;
- linear interpolation is used in a band if the model is at fault, **or** if the median
  rms O exceeds the median rms of the ``srf`` - ``linear`` change it is meant to make;
- secondary: the structure of Ld / Ed_L in the band with each shape, relative to linear.

**Added after the first run** (post hoc, reported apart from the rule):

- 122304 has one E spectrometer and two calibration periods whose field p agree but whose
  choices differ.  ``pooled``: both periods together; ``seeds``: how often the bootstrap
  noise flips a choice; ``shape_effect``: what the choice changes in the solar windows;
- the second O2 criterion compares all of O with the correction, but ``srf`` interpolates
  O along with E, so a wrong band *depth* mostly cancels.  ``o2_model_error``: the O2
  column scale k that E wants is fitted; then a band with that k is observed on both grids
  and corrected with the k = 1 model, which gives the true error of ``srf`` and ``linear``.

Outputs: ``l1a_shape{,_synthetic,_windows,_o2,_o2_summary,_o2_model}.csv`` here, ``figs/l1a/shape.png``
and ``o2_bands.png``; the chi2 profiles in ``$OS_COLOR/hypernet/wiggles/phase0/
shape_profiles.parquet``.  Run from the repository root::

    python -m hypernet.wiggles.l1a_shape [--refit] [--workers N]
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')

import argparse  # noqa: E402
import zlib  # noqa: E402
from multiprocessing import get_context  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402
from scipy.signal import fftconvolve  # noqa: E402

from hypernet import edinterp, emod, srf, srfcal, whn_l1a, whn_srf  # noqa: E402
from hypernet.wiggles import OUT, WIGGLES_DIR  # noqa: E402
from hypernet.wiggles import l1a_window_pattern as wp  # noqa: E402

PROFILES = os.path.join(OUT, 'shape_profiles.parquet')
NARROW = ('HYPSTAR_120242', 'HYPSTAR_122302', 'HYPSTAR_122304')
WINDOWS = srf.template_windows()
P = np.array([1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 4.0, 4.5, 5.2, 6.0])
W = np.arange(1.0, 5.05, 0.1)           # FWHM, nm
LAM = np.arange(376.0, 899.0, 0.01)     # the reference grid
LINE_HPA = (500.0, 700.0)               # line pressures tried in the O2 bands
STEP = 5                                # tables every 0.05 nm
N_BOOT = 4000
BANDS = {'O2-A': (755.0, 775.0), 'O2-B': (684.0, 700.0)}
GROUP = ['system_id', 'cal_period']
_S = {}


# --- the profile fit --------------------------------------------------------------------

def table(flux, ps=P):
    """``flux`` (on LAM) through every (p, FWHM): array (p, W, lam every 0.05 nm)."""
    out = np.empty((len(ps), W.size, LAM[::STEP].size))
    for i, p in enumerate(ps):
        for j, f in enumerate(W):
            h = 3.0 * f
            dx = np.arange(-round(h / 0.01), round(h / 0.01) + 1) * 0.01
            k = srf.srf_kernel(dx, f / srf.FWHM_PER_SIGMA, 'supergauss', p)
            out[i, j] = fftconvolve(flux, k / k.sum(), 'same')[::STEP]
    return out


def lookup(tab, fwhm, lam):
    """``tab`` (W, lam) at FWHM and wavelength: quadratic in FWHM, cubic in wavelength."""
    lam = np.asarray(lam, float)
    f = np.broadcast_to(np.asarray(fwhm, float), lam.shape)
    j = np.clip(np.round((f - W[0]) / 0.1).astype(int), 1, W.size - 2)
    t = (f - W[j]) / 0.1
    q = (lam - LAM[0]) / (0.01 * STEP)
    k = np.clip(np.floor(q).astype(int), 1, tab.shape[1] - 3)
    u = q - k
    cw = (0.5 * t * (t - 1), 1 - t * t, 0.5 * t * (t + 1))
    cl = (-u * (u - 1) * (u - 2) / 6, (u + 1) * (u - 1) * (u - 2) / 2,
          -(u + 1) * u * (u - 2) / 2, (u + 1) * u * (u - 1) / 6)
    out = 0.0
    for a, ca in zip((-1, 0, 1), cw):
        for b, cb in zip((-1, 0, 1, 2), cl):
            out = out + ca * cb * tab[j + a, k + b]
    return out


def profile_window(x, y, e, tabs, start=(2.6, 0.0)):
    """``(chi2, fwhm, dlam)`` at every p of ``tabs``: linear baseline, free width and shift.
    NaN where the fit leaves the width range or |dlam| <= 1.2 nm."""
    B = np.column_stack([np.ones_like(x), (x - x.mean()) / 5.0]) / e[:, None]
    yy = y / e

    def solve(tab, f, d):
        A = B * lookup(tab, f, x - d)[:, None]
        c = np.linalg.lstsq(A, yy, rcond=None)[0]
        r = yy - A @ c
        return float(r @ r), r, c, A
    n = len(tabs)
    out = np.full((n, 3), np.nan)
    # coarse search at the p nearest 2, then walk outwards
    i0 = int(np.argmin(np.abs(P - 2.0))) if n == P.size else 0
    best = min(((solve(tabs[i0], f, d)[0], f, d) for f in np.arange(1.6, 4.3, 0.4)
                for d in np.arange(-0.9, 0.91, 0.3)))
    warm = {i0: best[1:]}
    for i in list(range(i0, n)) + list(range(i0 - 1, -1, -1)):
        f, d = warm[i]
        c2, r, c, A = solve(tabs[i], f, d)
        for _ in range(25):
            h = 1e-3
            J = np.column_stack([A] + [
                (B @ c) * (lookup(tabs[i], f + a, x - d - b) -
                           lookup(tabs[i], f - a, x - d + b)) / (2 * h)
                for a, b in ((h, 0.0), (0.0, h))])
            s = np.linalg.lstsq(J, r, rcond=None)[0][2:]
            s = s * min(1.0, 0.3 / max(np.abs(s).max(), 1e-12))
            g = 1.0
            while g > 1e-3:
                f1, d1 = f + g * s[0], d + g * s[1]
                if W[0] < f1 < W[-1] and abs(d1) < 1.5:
                    t = solve(tabs[i], f1, d1)
                    if t[0] <= c2:
                        break
                g *= 0.4
            else:
                break
            done = c2 - t[0] < 1e-6 * max(c2, 1.0)
            f, d = f1, d1
            c2, r, c, A = t
            if done:
                break
        if W[0] + 0.15 < f < W[-1] - 0.15 and abs(d) < 1.2:
            out[i] = c2, f, d
        for k in (i + 1, i - 1):
            warm.setdefault(k, (f, d))
    return out


def profile_spectrum(w, y, e, tabs):
    rows = []
    for lo, hi in WINDOWS:
        m = (w >= lo) & (w <= hi) & np.isfinite(y) & np.isfinite(e) & (e > 0)
        o = profile_window(w[m], y[m], e[m], tabs)
        rows.append(pd.DataFrame(dict(lam_center=0.5 * (lo + hi), p=P, chi2=o[:, 0],
                                      fwhm=o[:, 1], dlam=o[:, 2], npix=int(m.sum()))))
    return pd.concat(rows)


# --- one sequence -----------------------------------------------------------------------

def _init():
    _S['f0'] = np.interp(LAM, *whn_srf.load_reference('air'))
    # HSRS at 0.005 nm: average, do not sample
    _S['f0'] = emod.f0_on_grid(LAM)
    _S['tabs'] = table(_S['f0'])
    r = pd.read_parquet(wp.RESID)
    g, v = wp.common_residual(r, 'hsrs', 'Ld')
    _S['misfit'] = lambda lam: np.interp(lam, g, v)
    _S['lab'] = {}


def _tab_at(p):
    k = round(float(p), 4)
    if k not in _S['lab']:
        _S['lab'][k] = table(_S['f0'], [p])[0]
    return _S['lab'][k]


def fit_one(a):
    r, mods = a
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    spec = whn_srf.channel_spectra(irr, rad)
    out = []
    keys = {k: r[k] for k in GROUP + ['row', 'sequence_time', 'sza_l1a']}
    for ch in ('E', 'Ld'):
        w, sc = spec[ch]
        y, e, _ = srf.scan_errors(sc, flatten_px=whn_srf.FLATTEN_PX)
        out.append(profile_spectrum(w, y, e, _S['tabs']).assign(channel=ch, kind='data', **keys))
        if ch != 'E':
            continue
        if np.isfinite(r['water_mm']):
            am = float(emod.kasten_young_airmass(r['sza_l1a']))
            L = np.clip(LAM, 380.5, None)
            t = emod.gas_transmittance(LAM[LAM >= 380.5], am, r['water_mm'] / am)
            t = np.interp(L, LAM[LAM >= 380.5], t) * emod.ozone_transmittance(LAM, am)
            out.append(profile_spectrum(w, y, e, table(_S['f0'] * t)).assign(
                channel=ch, kind='telluric', **keys))
        if r['system_id'] in NARROW:
            band = (w > 385) & (w < 890)
            for truth, p, m in (('gauss', 2.0, mods['template']),
                                ('lab', r['p_lab'], mods['template_sg_lab'])):
                R = np.full(w.size, np.nan)
                f = srf.fwhm_at(w[band], m[0], m[1], m[2])
                R[band] = lookup(_tab_at(p), f, w[band])
                for kind in ('noise', 'misfit'):
                    # crc32: the same noise whatever the process
                    rng = np.random.default_rng(zlib.crc32(
                        (r['sequence_time'] + r['row'] + truth + kind).encode()))
                    s = R * (1 + (_S['misfit'](w) if kind == 'misfit' else 0.0))
                    s = s * (1 + (e / y) * rng.normal(size=w.size))
                    out.append(profile_spectrum(w, s, s * e / y, _S['tabs']).assign(
                        channel=ch, kind='%s, true %s' % (kind, truth), **keys))
    return pd.concat(out)


def sequences():
    idx = pd.read_parquet(os.path.join(OUT, 'request_index.parquet'))
    f = pd.read_parquet(wp.FITS)
    f = f[(f['variant'] == 'hsrs') & (f['channel'] == 'E') & f['in_table'].astype(bool)]
    f = f.drop_duplicates(['row', 'sequence_time'])[['row', 'sequence_time', 'water_mm']]
    s = pd.read_parquet(os.path.join(OUT, 'srf_models.parquet'))
    s = s[(s['channel'] == 'E')]
    q = f.merge(idx, on=['row', 'sequence_time'])
    q = q.merge(s[s['method'] == 'template'][['row', 'sequence_time', 'p_lab']],
                on=['row', 'sequence_time'])
    mods = {k: {m: ([g.iloc[0][c] for c in ('c0', 'c1', 'c2')], g.iloc[0]['lam_ref'],
                    g.iloc[0]['lam_scale']) for m, g in t.groupby('method')}
            for k, t in s.groupby(['row', 'sequence_time'])}
    return q, mods


def refit(workers):
    q, mods = sequences()
    jobs = [(r, mods[r['row'], r['sequence_time']]) for r in q.to_dict('records')]
    with get_context('spawn').Pool(workers, _init) as pool:
        t = pd.concat(pool.map(fit_one, jobs, chunksize=1), ignore_index=True)
    t = t.merge(q[['row', 'sequence_time', 'p_lab']], on=['row', 'sequence_time'])
    t.to_parquet(PROFILES)
    return t


# --- the rule ---------------------------------------------------------------------------

def cube(t):
    """``(chi2 [sequence, window, p], windows)``; a window-sequence that fails at any p is 0
    everywhere, so it takes no part."""
    w = t.pivot_table(index='sequence_time', columns=['lam_center', 'p'], values='chi2',
                      dropna=False)
    lam = np.unique(t['lam_center'])
    c = w.values.reshape(len(w), lam.size, P.size)
    bad = ~np.isfinite(c).all(axis=2)
    c[bad] = 0.0
    return c, lam, 1 - bad.mean()


def p_min(S):
    """Minimum of the summed chi2 (last axis: P), by a spline in ln p."""
    g = np.linspace(np.log(P[0]), np.log(P[-1]), 901)
    v = CubicSpline(np.log(P), S, axis=-1)(g)
    return np.exp(g[np.argmin(v, axis=-1)])


def shared_p(c, rng, n=N_BOOT):
    """``(p, lo, hi, sd)``: best shared p and its two-way bootstrap 95 % interval."""
    ns, nw = c.shape[:2]
    ws = rng.multinomial(ns, np.ones(ns) / ns, n).astype(float)
    ww = rng.multinomial(nw, np.ones(nw) / nw, n).astype(float)
    b = p_min(np.einsum('bs,bw,swp->bp', ws, ww, c, optimize=True))
    return float(p_min(c.sum(axis=(0, 1)))), *np.percentile(b, [2.5, 97.5]), float(b.std())


def decide(lo, hi, p_lab):
    g, l = lo <= 2.0 <= hi, lo <= p_lab <= hi
    return 'lab (undecided)' if g and l else 'gauss' if g else 'lab' if l else 'field'


def rule(t, min_scaled=False, drop=()):
    rows = []
    for (inst, cal), g in t.groupby(GROUP):
        c, lam, frac = cube(g)
        c = c[:, ~np.isin(lam, drop)]
        if min_scaled:
            m = c.min(axis=2, keepdims=True)
            c = np.where(m > 0, c / np.where(m > 0, m, 1), 0.0) * 19
        p, lo, hi, sd = shared_p(c, np.random.default_rng(8))
        S = c.sum(axis=(0, 1))
        at = lambda z: float(CubicSpline(np.log(P), S)(np.log(z)))  # noqa: E731
        pl = float(g['p_lab'].iloc[0])
        gain = c.sum(axis=0)
        gain = gain[:, np.argmin(np.abs(P - 2))] - gain.min(axis=1)
        rows.append(dict(system_id=inst, cal_period=cal, n_seq=c.shape[0], frac_used=frac,
                         p=p, p_lo=lo, p_hi=hi, p_sd=sd, p_lab=pl, choice=decide(lo, hi, pl),
                         chi2_lab_over_gauss=at(pl) / at(2.0), chi2_field_over_gauss=at(p) / at(2.0),
                         top_window_share=float(gain.max() / gain.sum())))
    return pd.DataFrame(rows)


def old_rule():
    t = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    t = t[(t['split'] == 'cal') & t['in_table'].astype(bool) & (t['channel'] == 'E') & t['ok']]
    w = t.pivot_table(index=GROUP + ['sequence_time', 'lam_center'], columns='fit',
                      values='chi2_nu').dropna()
    r = pd.DataFrame(dict(free=w['sg_free'] / w['gauss'], lab=w['sg_lab'] / w['gauss']))
    o = r.groupby(level=GROUP).median().add_prefix('old_ratio_')
    o['old_choice'] = np.where(o['old_ratio_free'] < 0.5, 'super-Gaussian', 'gauss')
    return o.reset_index()


def per_window(t):
    """Best p of each window, summed over the sequences of a group."""
    rows = []
    for k, g in t.groupby(GROUP + ['channel', 'kind']):
        c, lam, _ = cube(g)
        for i, z in enumerate(lam):
            S = c[:, i].sum(axis=0)
            if S.any():
                rows.append(dict(zip(GROUP + ['channel', 'kind'], k), lam_center=z,
                                 p=p_min(S), chi2_gain=float(S[3] - S.min()),
                                 ratio=float(S.min() / S[3])))
    return pd.DataFrame(rows)


# --- the O2 bands -----------------------------------------------------------------------

def width_model(t, inst, cal, channel, p):
    """The group's FWHM(lambda) at exponent p: median per window over the sequences, then a
    quadratic with equal window weights (JXP, Q&A Task 3)."""
    g = t[(t['system_id'] == inst) & (t['cal_period'] == cal) & (t['channel'] == channel) &
          (t['kind'] == 'data')]
    w = g.pivot_table(index='lam_center', columns='p', values='fwhm', aggfunc='median').dropna()
    f = CubicSpline(np.log(P), w.values, axis=1)(np.log(p))
    d = pd.DataFrame(dict(name='w', lam_air=w.index.values, fwhm=f, fwhm_err=0.05, dmu=0.0,
                          mu_err=0.05, blend=False, use_for_srf=True, ok=True))
    kw = {} if p == 2.0 else dict(shape='supergauss', shape_par=float(p))
    return srf.SRFModel.from_lines(channel, d, scale_cov=True, instrument=inst, **kw)


def _flat(x, v):
    u = x - x.mean()
    return v / np.polyval(np.polyfit(u, v, 1), u) - 1.0


def _scaled(w, s):
    return w + s['shift'] + s['stretch'] * (w - srfcal.LAM0) / srfcal.HALF


def o2_one(a):
    r, models, scale, chosen = a
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    am = float(emod.kasten_young_airmass(r['sza_l1a']))
    water = r['water_mm'] if np.isfinite(r['water_mm']) else 20.0
    e = emod._model_entry(emod.build_emod(r['sza_l1a'], pwv_mm=water / am, cache=False),
                          emod.DIFFUSE_FRACTION)
    E = np.nanmean(irr['scans'], axis=1)
    Ld = np.nanmean(rad['Ld']['scans'], axis=1)
    wE, wL = _scaled(irr['wave'], scale['E']), _scaled(rad['wave'], scale['Ld'])
    lin = np.interp(rad['wave'], irr['wave'], E)
    mods = {k: m for k, m in models.items() if k != 'L'}
    band = (wE > 670) & (wE < 790)
    mE = {k: srf.convolve_to_grid(e['lam'], e['E'], wE[band], m, cache=False)
          for k, m in mods.items()}
    ch = mods[chosen]
    up = srf.convolve_to_grid(e['lam'], e['E'], wE[band],
                              lambda z: np.asarray(ch.fwhm(z)) + np.asarray(ch.fwhm_err(z)),
                              cache=False, shape=ch.shape, shape_par=ch.shape_par)
    Ed = {k: edinterp.interpolate_ed_to_l(wE, E, wL, emod=(e['lam'], e['E']), srf_irr=m,
                                          srf_rad=models['L'], method='srf')
          for k, m in mods.items()}
    rows = []
    for b, (lo, hi) in BANDS.items():
        m = (wE[band] > lo) & (wE[band] < hi)
        x = wE[band][m]
        q = (rad['wave'] > lo) & (rad['wave'] < hi)
        d = dict(band=b, airmass=am, sza=r['sza_l1a'], chosen=chosen,
                 **{k: r[k] for k in GROUP + ['sequence_time']})
        for k in mods:
            d['rms_O_' + k] = wp.rms(_flat(x, E[band][m] / mE[k][m]))
        O = _flat(x, E[band][m] / mE[chosen][m])
        S = {'shape_' + k: _flat(x, v[m] / mE[chosen][m]) for k, v in mE.items() if k != chosen}
        S['width'] = _flat(x, up[m] / mE[chosen][m])
        for k, v in S.items():
            d['rms_S_' + k] = wp.rms(v)
            d['alpha_' + k] = float(O @ v / (v @ v))
        d['depth'] = float(1 - (mE[chosen][m] / np.percentile(mE[chosen][m], 95)).min())
        d['struct_linear'] = wp.rms(np.diff(Ld[q] / lin[q], 2) / np.mean(Ld[q] / lin[q]))
        for k, v in Ed.items():
            d['rms_dEd_' + k] = wp.rms(v[q] / lin[q] - np.mean(v[q] / lin[q]))
            d['struct_' + k] = wp.rms(np.diff(Ld[q] / v[q], 2) / np.mean(Ld[q] / v[q]))
        rows.append(d)
    return pd.DataFrame(rows)


def o2_test(t, choice, workers, fn=None):
    fn = fn or o2_one
    q, _ = sequences()
    q = q[q['system_id'].isin(NARROW)]
    sc = pd.read_parquet(os.path.join(OUT, 'scale_fits.parquet'))
    sc = {k: g.set_index('channel')[['shift', 'stretch']].T.to_dict()
          for k, g in sc.groupby(['row', 'sequence_time'])}
    models, name = {}, {}
    for c in choice.itertuples():
        k = (c.system_id, c.cal_period)
        models[k] = dict(gauss=width_model(t, *k, 'E', 2.0), lab=width_model(t, *k, 'E', c.p_lab),
                         field=width_model(t, *k, 'E', c.p), L=width_model(t, *k, 'Ld', 2.0))
        name[k] = c.choice.split()[0]
    jobs = [(r, models[r['system_id'], r['cal_period']], sc[r['row'], r['sequence_time']],
             name[r['system_id'], r['cal_period']]) for r in q.to_dict('records')]
    with get_context('spawn').Pool(workers) as pool:
        return pd.concat(pool.map(fn, jobs, chunksize=1), ignore_index=True)


def slope(x, y, groups):
    """Slope of y on x with a mean per group: ``(slope, error, n)``."""
    d = pd.DataFrame(dict(x=np.asarray(x), y=np.asarray(y), g=groups)).dropna()
    u, v = (d[c] - d.groupby('g')[c].transform('mean') for c in 'xy')
    b = float((u @ v) / (u @ u))
    se = float(np.sqrt(np.sum((v - b * u) ** 2) / (len(d) - 1 - d['g'].nunique()) / (u @ u)))
    return b, se, len(d)


def o2_summary(o):
    rows = []
    o = o.assign(g=o['system_id'] + ' ' + o['cal_period'])
    for b, t in o.groupby('band'):
        ro = np.array([t['rms_O_' + c].loc[i] for i, c in t['chosen'].items()])
        de = np.array([t['rms_dEd_' + c].loc[i] for i, c in t['chosen'].items()])
        cols = [c for c in t if c.startswith('rms_S_')]
        for c in cols:
            s, se, n = slope(t['airmass'], np.log(ro / t[c]), t['g'])
            a, ae, _ = slope(t['airmass'], t[c.replace('rms_S_', 'alpha_')], t['g'])
            rows.append(dict(band=b, test='ln(O/S) per air mass', S=c[6:], value=s, err=se, t=s / se,
                             n=n, median_ratio=float(np.nanmedian(ro / t[c]))))
            rows.append(dict(band=b, test='projection of O on S, per air mass', S=c[6:], value=a,
                             err=ae, t=a / ae, n=n,
                             median_ratio=float(t[c.replace('rms_S_', 'alpha_')].median())))
        s, se, n = slope(t['airmass'], ro, t['g'])
        rows.append(dict(band=b, test='rms O per air mass', value=s, err=se, t=s / se, n=n,
                         median_ratio=float(np.median(ro))))
        rows.append(dict(band=b, test='rms O against rms(srf - linear)', value=float(np.median(ro)),
                         err=np.nan, n=n, median_ratio=float(np.median(ro / de))))
        for k in ('gauss', 'lab', 'field'):
            z = np.log(t['struct_' + k] / t['struct_linear'])
            s, se, n = slope(t['airmass'], z, t['g'])
            rows.append(dict(band=b, test='Ld/Ed_L structure over linear', S=k, value=s, err=se,
                             t=s / se, n=n, median_ratio=float(np.exp(z.median()))))
            rows.append(dict(band=b, test='rms O with this shape', S=k, n=n,
                             median_ratio=float(t['rms_O_' + k].median())))
    return pd.DataFrame(rows)


def pooled_and_seeds(d):
    """Post hoc checks on the choices; ``d``: the E data profiles."""
    g = d[d['system_id'] == 'HYPSTAR_122304']
    c, lam, _ = cube(g.assign(sequence_time=g['sequence_time'] + g['cal_period']))
    p, lo, hi, sd = shared_p(c, np.random.default_rng(8))
    print('\n122304, both periods together: p %.3f (%.3f to %.3f), lab 2.757 and 2.805' % (p, lo, hi))
    for (inst, cal), g in d[d['system_id'].isin(NARROW)].groupby(GROUP):
        c = cube(g)[0]
        pl = float(g['p_lab'].iloc[0])
        v = pd.Series([decide(*shared_p(c, np.random.default_rng(100 + i))[1:3], pl)
                       for i in range(40)]).value_counts()
        print('  %s %s: choices over 40 bootstrap seeds %s' % (inst, cal, v.to_dict()))
    return p


def shape_effect(t, choice, pooled):
    """Rms change over the solar windows (390-690 nm, 8-px high-pass) of the E model between
    two shapes, each with its own widths."""
    lam, f0 = LAM, emod.f0_on_grid(LAM)
    x = np.arange(392.0, 688.0, 0.47)
    for c in choice.itertuples():
        k = (c.system_id, c.cal_period)
        ps = dict(gauss=2.0, lab=c.p_lab, field=c.p)
        if '122304' in c.system_id:
            ps['pooled'] = pooled
        m = {n: srf.convolve_to_grid(lam, f0, x, width_model(t, *k, 'E', q), cache=False)
             for n, q in ps.items()}
        hp = lambda v: v / wp.gaussian_filter1d(v, wp.HP_PX) - 1  # noqa: E731
        print('  %s %s: lab against field %.3f %%, Gaussian against field %.3f %%%s' % (
            *k, 100 * wp.rms(hp(m['lab'] / m['field'])), 100 * wp.rms(hp(m['gauss'] / m['field'])),
            ', pooled against field %.3f %%' % (100 * wp.rms(hp(m['pooled'] / m['field'])))
            if 'pooled' in m else ''))


def o2_model_one(a):
    """The O2 scale k that E wants with each shape, and the error the k = 1 model causes."""
    r, models, scale, chosen = a
    irr, rad = whn_l1a.load_l1a_irr(r['L1A_IRR']), whn_l1a.load_l1a_rad(r['L1A_RAD'])
    am = float(emod.kasten_young_airmass(r['sza_l1a']))
    water = r['water_mm'] if np.isfinite(r['water_mm']) else 20.0
    lam = np.arange(670.0, 790.0, 0.01)
    f0 = emod.f0_on_grid(lam)
    lg, xo = emod.cross_section('O2', 379.0, 1001.0)
    _, xw = emod.cross_section('H2O', 379.0, 1001.0)
    z = (lg > 669) & (lg < 791)
    col = emod.columns(pwv_mm=water / am)
    to, tw, lg = xo[z] * col['O2'], xw[z] * col['H2O'], lg[z]
    fd = emod.DIFFUSE_FRACTION

    def flux(k, to=to):
        T = sum(w * np.exp(-m * (k * to + tw)) for w, m in ((1 - fd, am),
                                                            (fd, emod.DIFFUSE_AIRMASS)))
        return f0 * emod._bin_average(lg, T, lam)
    ks = np.array([0.5, 0.7, 0.85, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.5])
    F = {k: flux(k) for k in ks}
    E = np.nanmean(irr['scans'], axis=1)
    wE, wL = _scaled(irr['wave'], scale['E']), _scaled(rad['wave'], scale['Ld'])
    b = (wE > 680) & (wE < 780)
    M = {n: np.array([srf.convolve_to_grid(lam, F[k], wE[b], m, cache=False) for k in ks])
         for n, m in models.items() if n != 'L'}
    # the same column with lines as broad as at a lower pressure (cause of k < 1?)
    for hpa in LINE_HPA:
        lp, xp = emod.cross_section('O2', 379.0, 1001.0, pressure_hpa=hpa)
        tp = np.interp(lg, lp, xp) * col['O2']
        M['p%d' % hpa] = np.array([srf.convolve_to_grid(lam, flux(k, tp), wE[b], models[chosen],
                                                        cache=False) for k in ks])
    rows = []
    for band, (lo, hi) in BANDS.items():
        q = (wE[b] > lo) & (wE[b] < hi)
        x = wE[b][q]
        d = dict(band=band, airmass=am, chosen=chosen,
                 **{k: r[k] for k in GROUP + ['sequence_time']})
        best = {}
        for n, m in M.items():
            cs = CubicSpline(ks, m[:, q], axis=0)
            g = np.linspace(ks[0], ks[-1], 401)
            v = [wp.rms(_flat(x, E[b][q] / cs(k))) for k in g]
            i = int(np.argmin(v))
            best[n] = g[i]
            d['k_' + n], d['left_' + n] = g[i], v[i]
        # a band with the fitted k, seen on both grids and corrected with k = 1
        k = best[chosen]
        f_true = flux(k)
        eT = srf.convolve_to_grid(lam, f_true, wE[b], models[chosen], cache=False)
        u = (wL > lo) & (wL < hi)
        lT = srf.convolve_to_grid(lam, f_true, wL[u], models['L'], cache=False)
        e1 = srf.convolve_to_grid(lam, F[1.0], wE[b], models[chosen], cache=False)
        l1 = srf.convolve_to_grid(lam, F[1.0], wL[u], models['L'], cache=False)
        s = l1 * np.interp(wL[u], wE[b], eT / e1)
        n = np.interp(rad['wave'][u], irr['wave'][b], eT)
        d['err_srf'], d['err_linear'] = wp.rms(s / lT - 1), wp.rms(n / lT - 1)
        rows.append(d)
    return pd.DataFrame(rows)


# --- figures ----------------------------------------------------------------------------

def figures(t, res, o):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    blue, orange, green, grey = '#2a78d6', '#eb6834', '#1baf7a', '#8a8a86'

    def clean(a):
        a.grid(axis='both', color='#eceae4', lw=0.6)
        a.set_axisbelow(True)
        for s in ('top', 'right'):
            a.spines[s].set_visible(False)
    e = res[(res['channel'] == 'E') & (res['test'] == 'rule')]
    l = res[(res['channel'] == 'Ld') & (res['test'] == 'rule')]
    e = e.sort_values(['narrow', 'system_id', 'cal_period'], ascending=[False, True, True])
    fig, ax = plt.subplots(figsize=(8.6, 5), layout='constrained')
    y = np.arange(len(e))[::-1]
    ax.axvline(2, color=grey, lw=1, ls='--')
    ax.errorbar(e['p'], y, xerr=[e['p'] - e['p_lo'], e['p_hi'] - e['p']], fmt='o', color=blue,
                capsize=3, label='E, field (95 % interval)')
    ax.plot(e['p_lab'], y, 'D', color=orange, label='E, lab')
    m = l.set_index(GROUP).loc[list(zip(e['system_id'], e['cal_period']))]
    ax.errorbar(m['p'], y - .25, xerr=[m['p'] - m['p_lo'], m['p_hi'] - m['p']], fmt='s', ms=4,
                color=green, capsize=2, lw=1, label='Ld, field (Gaussian in the lab)')
    ax.set_yticks(y, ['%s, %s' % (a[-6:], b[:7]) for a, b in zip(e['system_id'], e['cal_period'])])
    ax.set_xlabel('super-Gaussian exponent p (2 = Gaussian)')
    ax.set_title('SRF shape from the solar lines', loc='left', fontsize=11)
    clean(ax)
    ax.legend(frameon=False, fontsize=9, loc='upper left', bbox_to_anchor=(1, 1))
    fig.savefig(os.path.join(WIGGLES_DIR, 'figs', 'l1a', 'shape.png'), dpi=150)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), layout='constrained')
    for a, (b, g) in zip(ax, o.groupby('band')):
        for (k, h), c in zip(g.groupby(GROUP), (blue, orange, green, '#4a3aa7')):
            a.plot(h['airmass'], [100 * h['rms_O_' + z].loc[i] for i, z in h['chosen'].items()],
                   'o', ms=5, color=c, label='%s, %s' % (k[0][-6:], k[1][:7]))
        a.set_title('%s: structure left in E / model' % b.replace('O2', 'O₂'), loc='left',
                    fontsize=11)
        a.set_xlabel('air mass')
        a.set_ylabel('rms (%)')
        a.set_ylim(0)
        clean(a)
    ax[0].legend(frameon=False, fontsize=8.5)
    fig.savefig(os.path.join(WIGGLES_DIR, 'figs', 'l1a', 'o2_bands.png'), dpi=150)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--refit', action='store_true')
    ap.add_argument('--workers', type=int, default=12)
    a = ap.parse_args(argv)
    t = refit(a.workers) if a.refit or not os.path.exists(PROFILES) else \
        pd.read_parquet(PROFILES)
    pd.set_option('display.width', 230, 'display.max_columns', 30)
    nar = t['system_id'].isin(NARROW)
    show = ['system_id', 'cal_period', 'n_seq', 'p', 'p_lo', 'p_hi', 'p_lab', 'choice',
            'chi2_lab_over_gauss', 'chi2_field_over_gauss', 'top_window_share', 'frac_used']

    # check against task 3 (Gaussian)
    q = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    q = q[(q['fit'] == 'gauss') & q['ok']][['row', 'sequence_time', 'channel', 'lam_center',
                                            'fwhm', 'chi2_nu', 'npix']]
    j = t[(t['kind'] == 'data') & (t['p'] == 2.0)].merge(
        q, on=['row', 'sequence_time', 'channel', 'lam_center'], suffixes=('', '_3'))
    print('against task 3 at p = 2: FWHM median |diff| %.4f nm, 99 %% %.4f; chi2 ratio median '
          '%.5f' % ((j['fwhm'] - j['fwhm_3']).abs().median(),
                    (j['fwhm'] - j['fwhm_3']).abs().quantile(.99),
                    (j['chi2'] / (j['chi2_nu'] * (j['npix_3'] - 4))).median()))

    syn = []
    for k in ('noise, true gauss', 'noise, true lab', 'misfit, true gauss', 'misfit, true lab'):
        syn.append(rule(t[t['kind'] == k]).assign(synthetic=k))
    syn = pd.concat(syn)
    syn.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape_synthetic.csv'), index=False,
               float_format='%.4f')
    print('\n1. SYNTHETIC\n' + syn[['synthetic'] + show[:-2]].round(3).to_string(index=False))

    d = t[t['kind'] == 'data']
    res = []
    for ch in ('E', 'Ld'):
        g = d[d['channel'] == ch]
        res.append(rule(g).assign(channel=ch, test='rule'))
        res.append(rule(g, min_scaled=True).assign(channel=ch, test='window chi2 scaled'))
        res.append(rule(g, drop=(395.0,)).assign(channel=ch, test='without 390-400 nm'))
    res.append(rule(t[t['kind'] == 'telluric']).assign(channel='E', test='telluric reference'))
    res = pd.concat(res, ignore_index=True)
    res['narrow'] = res['system_id'].isin(NARROW)
    res = res.merge(old_rule(), on=GROUP, how='left')
    res.loc[res['channel'] != 'E', ['old_ratio_free', 'old_ratio_lab', 'old_choice']] = np.nan
    res.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape.csv'), index=False, float_format='%.4f')
    for title, m in (('2. THE RULE, narrow-E instruments', (res['channel'] == 'E') &
                      res['narrow'] & (res['test'] == 'rule')),
                     ('3. CONTROLS: E of the others', (res['channel'] == 'E') & ~res['narrow'] &
                      (res['test'] == 'rule')),
                     ('   CONTROLS: Ld (p_lab shown is that of E)', (res['channel'] == 'Ld') &
                      (res['test'] == 'rule'))):
        print('\n' + title + '\n' + res[m][show + ['old_ratio_free', 'old_ratio_lab']]
              .round(3).to_string(index=False))
    m = res['test'] != 'rule'
    print('\n4. SENSITIVITY\n' + res[m & (res['narrow'] | (res['channel'] == 'Ld'))][
        ['test', 'channel'] + show[:2] + ['p', 'p_lo', 'p_hi', 'p_lab', 'choice']].round(2)
        .to_string(index=False))
    w = per_window(t[(t['kind'].isin(['data', 'telluric'])) & (nar | (t['channel'] == 'Ld'))])
    w.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape_windows.csv'), index=False, float_format='%.4g')
    print('\nbest p by window (data)\n' + w[w['kind'] == 'data'].pivot_table(
        index='lam_center', columns=['channel'] + GROUP, values='p').round(1).rename(
            columns=lambda c: str(c)[-10:]).to_string())
    choice = res[(res['channel'] == 'E') & res['narrow'] & (res['test'] == 'rule')]

    o = o2_test(t, choice, a.workers)
    o.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape_o2.csv'), index=False, float_format='%.5g')
    s = o2_summary(o)
    s.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape_o2_summary.csv'), index=False,
             float_format='%.4g')
    print('\n5. O2 BANDS: %d sequences, air mass %.2f-%.2f\n' % (
        len(o) / 2, o['airmass'].min(), o['airmass'].max()) + s.round(4).to_string(index=False))
    c = [x for x in o if x.startswith(('rms_O', 'struct', 'rms_dEd'))]
    print(o.groupby(['band', 'system_id', 'cal_period'])[c].median().round(4).T.to_string())
    figures(t, res, o)

    print('\n6. POST HOC')
    pooled = pooled_and_seeds(d[d['channel'] == 'E'])
    print('rms change of the E model in the solar windows:')
    shape_effect(t, choice, pooled)
    from hypernet import labcal
    for r in res[(res['channel'] == 'Ld') & (res['test'] == 'rule')].itertuples():
        pl = labcal.lab_shape(r.system_id, 'L')['p']
        print('  Ld %s %s: field %.2f (%.2f to %.2f), lab L p %.2f: %s' % (
            r.system_id, r.cal_period[:7], r.p, r.p_lo, r.p_hi, pl,
            'inside' if r.p_lo <= pl <= r.p_hi else 'outside'))
    m = o2_test(t, choice, a.workers, o2_model_one)
    m.to_csv(os.path.join(WIGGLES_DIR, 'l1a_shape_o2_model.csv'), index=False,
             float_format='%.5g')
    for b, g in m.groupby('band'):
        kk = np.array([g['k_' + c].loc[i] for i, c in g['chosen'].items()])
        s, se, _ = slope(g['airmass'], kk, g['system_id'] + g['cal_period'])
        print('%s: O2 scale wanted by E, chosen shape: median %.2f, quartiles %.2f-%.2f, per air '
              'mass %+.3f +- %.3f' % (b, np.median(kk), *np.percentile(kk, [25, 75]), s, se))
        for h in LINE_HPA:
            s, se, _ = slope(g['airmass'], g['k_p%d' % h], g['system_id'] + g['cal_period'])
            print('  lines at %d hPa: k %.2f, per air mass %+.3f +- %.3f, left %.4f (1013 hPa: %.4f)'
                  % (h, g['k_p%d' % h].median(), s, se, g['left_p%d' % h].median(),
                     np.median([g['left_' + c].loc[i] for i, c in g['chosen'].items()])))
        g = g.assign(lowest=g[['left_gauss', 'left_lab', 'left_field']].idxmin(axis=1),
                     better=g['err_srf'] < g['err_linear'], k=kk)
        print(g.groupby(GROUP)[['k', 'k_gauss', 'k_lab', 'k_field', 'left_gauss', 'left_lab',
                                'left_field', 'err_srf', 'err_linear', 'better']]
              .agg({**{c: 'median' for c in ('k', 'k_gauss', 'k_lab', 'k_field', 'left_gauss',
                                            'left_lab', 'left_field', 'err_srf', 'err_linear')},
                    'better': 'mean'}).round(4).T.to_string())
        print('  shape that leaves least once k is free:', g['lowest'].value_counts().to_dict(),
              '; srf error / linear error: median %.2f' % (g['err_srf'] / g['err_linear']).median())


if __name__ == '__main__':
    main()
