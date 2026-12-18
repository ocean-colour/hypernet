"""High-resolution model irradiance (Emod) for the wiggles twin experiment.

``build_emod(sza, ...)`` returns, on a regular 0.01 nm air-wavelength grid
over 380-1000 nm:

- F0, the TSIS-1 HSRS v2 (``hypernet.refspec``), bin-averaged;
- the direct-beam transmittance, for the Kasten & Young (1989) air mass of
  the SZA;
- the diffuse transmittance, for an effective diffuse air mass
  (:data:`DIFFUSE_AIRMASS`, see below).

The transmittances include O2 and H2O line-by-line absorption from HITRAN via
HAPI (Kochanov et al. 2016; Gordon et al. 2022) and O3 from Serdyuchenko et
al. (2014).  Rayleigh, aerosol and the angular structure of the sky are
*not* included: they are smooth, and OSOAA supplies them on a 5 nm grid
(Phase 1 task 5); the twin experiment multiplies the two.

Started for Phase 0 task 8d(i), where the telluric bands are fitted in the
template SRF fit; completed in Phase 1 task 4.

Approximations (good at the 3 nm HYPSTAR resolution, stated for Phase 1):

- One homogeneous layer at ``pressure_hpa`` and ``temperature_k`` (Voigt
  profiles, air-broadened).  The real column is pressure-weighted; lines
  from high, low-pressure air are narrower.
- Columns for one air mass: O2 = 0.2095 x the dry-air column for the
  surface pressure; H2O from the precipitable water vapour.
- The HITRAN line lists are fetched once with ``hapi.fetch`` (main
  isotopologue, 10000-26400 cm-1, i.e. 379-1000 nm) into
  ``$OS_COLOR/hypernet/wiggles/ref/hitran``.  Cross-sections are cached as
  npz next to them.
- O2-O2 collision-induced absorption (477, 577, 630 nm) is not in the
  HITRAN line lists, so it is not modelled.  It is broad (several nm) and
  weak (a few per cent).  ``build_emod(o4=True)`` adds it, and
  ``no2_column=`` adds NO2, both as tests (tech-note edits, prompt 2); the
  defaults leave them out.
- O3 at a single temperature (default 293 K, Phase 1 Q&A Q7).  The Chappuis
  band that matters here (450-750 nm) changes by only a few per cent between
  223 and 293 K.
- **Diffuse air mass.**  Skylight is scattered mostly at altitude, above
  most of the water vapour, and reaches the surface from all directions.  Its
  gas path is approximated by the two-stream diffusivity factor, 1.66 (the
  mean secant of an isotropic radiance field), independent of the SZA.  The
  direct beam's path above the scattering height is ignored.  Case (vi) of
  the twin experiment (a wrong Emod) bounds the effect.
"""

import os

import numpy as np

from hypernet import srf

#: HITRAN molecule numbers (main isotopologue only).
MOLECULES = {'O2': 7, 'H2O': 1}
#: Wavenumber range of the cached line lists, cm-1.
NU_RANGE = (10000.0, 26400.0)
AVOGADRO = 6.02214076e23
#: Dry-air column for 1013.25 hPa, molecules cm-2 (p / (m_air g)).
AIR_COLUMN_1ATM = 101325.0 / (28.964e-3 / AVOGADRO * 9.80665) * 1e-4
O2_VMR = 0.2095
#: Effective air mass of the diffuse (sky) irradiance: the two-stream
#: diffusivity factor (see the module docstring).
DIFFUSE_AIRMASS = 1.66
#: One Dobson unit, molecules cm-2.
DU = 2.6867e16
#: Serdyuchenko et al. (2014) O3 cross-sections, IUP Bremen, 213-1100 nm at
#: 0.01 nm, vacuum wavelengths, 11 temperatures 193-293 K.
OZONE_URL = ('https://www.iup.uni-bremen.de/gruppen/molspec/downloads/'
             'serdyuchenkogorshelev5digits.dat')
#: SHA-256 of that file as downloaded on 2026-10-04.
OZONE_SHA256 = '4dfbf021b746512c192df5f0d43c54cee6ea3b4365bb490bcf6ed347f0ce7092'
OZONE_TEMPS = (293, 283, 273, 263, 253, 243, 233, 223, 213, 203, 193)


def hitran_dir():
    """``$OS_COLOR/hypernet/wiggles/ref/hitran`` (created if needed)."""
    d = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'ref', 'hitran')
    os.makedirs(d, exist_ok=True)
    return d


def _hapi():
    import hapi
    cwd = os.getcwd()
    try:
        os.chdir(hitran_dir())              # HAPI writes its cache in the cwd
        hapi.db_begin(hitran_dir())
    finally:
        os.chdir(cwd)
    return hapi


def fetch_lines(molecule):
    """Fetch the HITRAN lines of ``molecule`` once (needs network)."""
    if os.path.exists(os.path.join(hitran_dir(), molecule + '.data')):
        return
    hapi = _hapi()
    hapi.fetch(molecule, MOLECULES[molecule], 1, *NU_RANGE)


def cross_section(molecule, lam_min, lam_max, step_cm=0.02, pressure_hpa=1013.25,
                  temperature_k=296.0, frame='air'):
    """Absorption cross-section (cm2 / molecule) on a wavelength grid.

    Computed with ``hapi.absorptionCoefficient_Voigt`` on a uniform wavenumber
    grid (``step_cm``) and cached as npz.

    Returns
    -------
    tuple
        ``(lam, sigma)``: wavelength (nm, ascending; air or vacuum) and
        cross-section.
    """
    tag = '%s_%.1f_%.1f_%.3f_%.1f_%.1f.npz' % (molecule, lam_min, lam_max, step_cm,
                                                pressure_hpa, temperature_k)
    path = os.path.join(hitran_dir(), 'xsec_' + tag)
    if os.path.exists(path):
        d = np.load(path)
        nu, xs = d['nu'], d['xs']
    else:
        fetch_lines(molecule)
        hapi = _hapi()
        numin, numax = 1e7 / lam_max, 1e7 / lam_min
        nu, xs = hapi.absorptionCoefficient_Voigt(
            SourceTables=molecule, WavenumberRange=[numin, numax], WavenumberStep=step_cm,
            Environment={'p': pressure_hpa / 1013.25, 'T': temperature_k},
            Diluent={'air': 1.0}, HITRAN_units=True)
        nu, xs = np.asarray(nu), np.asarray(xs)
        np.savez(path, nu=nu, xs=xs)
    lam = 1e7 / nu[::-1]                     # vacuum nm, ascending
    if frame == 'air':
        lam = srf.vac_to_air(lam)
    return lam, xs[::-1]


def columns(pwv_mm=15.0, pressure_hpa=1013.25):
    """Vertical columns (molecules cm-2) for one air mass: O2 and H2O."""
    air = AIR_COLUMN_1ATM * pressure_hpa / 1013.25
    h2o = pwv_mm * 0.1 / 18.01528 * AVOGADRO        # mm -> g cm-2 -> molecules cm-2
    return {'O2': O2_VMR * air, 'H2O': h2o}


def optical_depth(lam, molecule, pwv_mm=15.0, pressure_hpa=1013.25, temperature_k=296.0,
                  step_cm=0.02, frame='air'):
    """Vertical (air mass 1) optical depth of ``molecule`` interpolated onto
    ``lam`` (nm)."""
    lam = np.asarray(lam, dtype=float)
    lo, hi = float(np.floor(lam.min())) - 1.0, float(np.ceil(lam.max())) + 1.0
    lg, xs = cross_section(molecule, lo, hi, step_cm, pressure_hpa, temperature_k, frame)
    col = columns(pwv_mm, pressure_hpa)[molecule]
    return np.interp(lam, lg, xs * col, left=0.0, right=0.0)


def _bin_average(x, y, x_out):
    """Mean of y(x) in bins centred on ``x_out`` (edges at the midpoints).

    ``x`` must be ascending and finer than ``x_out``.  Flux-conserving: it
    integrates the trapezoid rule on ``x``.
    """
    x_out = np.asarray(x_out, dtype=float)
    edges = np.empty(x_out.size + 1)
    edges[1:-1] = 0.5 * (x_out[1:] + x_out[:-1])
    edges[0] = x_out[0] - 0.5 * (x_out[1] - x_out[0])
    edges[-1] = x_out[-1] + 0.5 * (x_out[-1] - x_out[-2])
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(x))])
    c = np.interp(edges, x, cum)
    return np.diff(c) / np.diff(edges)


def gas_transmittance(lam, airmass, pwv_mm=15.0, pressure_hpa=1013.25, temperature_k=296.0,
                      molecules=('O2', 'H2O'), step_cm=0.02, frame='air', bin_average=True):
    """Slant-path O2 + H2O transmittance on ``lam`` (nm).

    exp(-airmass * sum tau) is computed on the fine HITRAN grid (``step_cm``)
    and, with ``bin_average``, averaged into bins centred on ``lam``, which
    is right for an output grid coarser than the lines (e.g. 0.01 nm).
    Otherwise tau is interpolated onto ``lam``.
    """
    lam = np.asarray(lam, dtype=float)
    if not bin_average:
        tau = sum(optical_depth(lam, m, pwv_mm, pressure_hpa, temperature_k, step_cm, frame)
                  for m in molecules)
        return np.exp(-airmass * tau)
    lo, hi = float(np.floor(lam.min())) - 1.0, float(np.ceil(lam.max())) + 1.0
    col = columns(pwv_mm, pressure_hpa)
    lg, tau = None, 0.0
    for m in molecules:
        lgm, xs = cross_section(m, lo, hi, step_cm, pressure_hpa, temperature_k, frame)
        if lg is None:
            lg = lgm
        tau = tau + np.interp(lg, lgm, xs * col[m])
    return _bin_average(lg, np.exp(-airmass * tau), lam)


# --- ozone ----------------------------------------------------------------------

def ozone_path():
    d = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'ref', 'ozone')
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, os.path.basename(OZONE_URL))


def fetch_ozone(verify=True):
    """Download the Serdyuchenko O3 file once; check its SHA-256."""
    import hashlib
    path = ozone_path()
    if not os.path.exists(path):
        import urllib.request
        urllib.request.urlretrieve(OZONE_URL, path + '.part')
        os.replace(path + '.part', path)
    if verify:
        h = hashlib.sha256(open(path, 'rb').read()).hexdigest()
        if h != OZONE_SHA256:
            raise ValueError('O3 cross-section checksum mismatch: %s' % path)
    return path


def ozone_cross_section(temperature_k=293.0, frame='air'):
    """O3 cross-section (cm2 / molecule) at the tabulated temperature nearest
    ``temperature_k``.

    Returns
    -------
    tuple
        ``(lam, sigma)``: nm (air or vacuum, ascending) and cm2 / molecule.
    """
    npz = ozone_path() + '.npz'
    if os.path.exists(npz):
        a = np.load(npz)['a']
    else:
        a = np.loadtxt(fetch_ozone(verify=False), skiprows=45)
        np.savez(npz, a=a)
    j = 1 + int(np.argmin(np.abs(np.array(OZONE_TEMPS) - temperature_k)))
    lam = a[:, 0]
    if frame == 'air':
        lam = srf.vac_to_air(lam)
    return lam, np.clip(a[:, j], 0.0, None)


def ozone_transmittance(lam, airmass, ozone_du=300.0, temperature_k=293.0, frame='air'):
    """Slant-path O3 transmittance on ``lam`` (nm) for ``ozone_du`` Dobson units."""
    lo, xs = ozone_cross_section(temperature_k, frame)
    return np.exp(-airmass * ozone_du * DU * np.interp(lam, lo, xs))


# --- NO2 and O2-O2: optional absorbers (tech-note edits, prompt 2) ---------------------
#
# Off by default: ``build_emod(no2_column=None, o4=False)`` is the model of every result
# so far.  Both files are from the MPI-Mainz UV/VIS Spectral Atlas (Keller-Rudek et al.
# 2013), downloaded on 2026-12-17 to ``$OS_COLOR/hypernet/ref/{no2,o4}/``.

#: Vandaele et al. (1998), JQSRT 59, 171: NO2 at 294 K, FTS at 2 cm-1, cm2 / molecule.
#: The 238-667 nm file is used below :data:`NO2_JOIN` nm, the 595-1000 nm (0.5 Torr) above.
NO2_URL = ('https://uv-vis-spectral-atlas-mainz.org/uvvis_data/cross_sections/'
           'Nitrogen%20oxides/')
NO2_FILES = {
    "NO2_Vandaele(1998)_294K_238-667nm.txt":
        'd59938d7dc2bc94abdd15d1225f5adc807830ff58a338f60c2b1c0297dfc0b93',
    "NO2_Vandaele(1998)_294K_595.20-999.84nm(p=0.5Torr).txt":
        'ccd7644cfa767c77ba7adce1e816861e5a48f7364a1ae25798a4fd3d342e4e30',
}
NO2_JOIN = 640.0
#: Hermans et al. (2011, as in the Mainz atlas): O2-O2 at 298 K, 335-667 nm,
#: cm5 / molecule2.  Bands at 446, 477, 532, 577 and 630 nm.
O4_URL = 'https://uv-vis-spectral-atlas-mainz.org/uvvis_data/cross_sections/Oxygen/'
O4_FILE = 'O4_Hermans(2011)_298K_335.59-666.63nm.txt'
O4_SHA256 = 'cc69669f312dd2a5b1c0253dc6afa16b2504751ff7b20fde7e3975665097b0c3'
#: Scale height of the air density (km) for the O2-O2 column: n_O2^2 falls with H / 2.
SCALE_HEIGHT_KM = 8.0
BOLTZMANN = 1.380649e-23


def ref_dir(sub):
    """``$OS_COLOR/hypernet/ref/<sub>`` (created if needed)."""
    d = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'ref', sub)
    os.makedirs(d, exist_ok=True)
    return d


def _fetch(url_base, name, sha256, sub):
    """Download ``name`` once into :func:`ref_dir` and check its SHA-256."""
    import hashlib
    import urllib.parse
    path = os.path.join(ref_dir(sub), name)
    if not os.path.exists(path):
        import urllib.request
        urllib.request.urlretrieve(url_base + urllib.parse.quote(name), path + '.part')
        os.replace(path + '.part', path)
    if hashlib.sha256(open(path, 'rb').read()).hexdigest() != sha256:
        raise ValueError('checksum mismatch: %s' % path)
    return path


def no2_cross_section(frame='air'):
    """NO2 cross-section at 294 K (cm2 / molecule), Vandaele et al. (1998), 238-1000 nm.

    The files give wavelengths from an FTS wavenumber scale, taken here as vacuum.

    Returns
    -------
    tuple
        ``(lam, sigma)``: nm (air or vacuum, ascending) and cm2 / molecule.
    """
    (a_name, a_sha), (b_name, b_sha) = NO2_FILES.items()
    a = np.loadtxt(_fetch(NO2_URL, a_name, a_sha, 'no2'))
    b = np.loadtxt(_fetch(NO2_URL, b_name, b_sha, 'no2'))
    x = np.concatenate([a[a[:, 0] < NO2_JOIN], b[b[:, 0] >= NO2_JOIN]])
    x = x[np.argsort(x[:, 0])]
    lam = srf.vac_to_air(x[:, 0]) if frame == 'air' else x[:, 0]
    return lam, np.clip(x[:, 1], 0.0, None)


def no2_transmittance(lam, airmass, column):
    """Slant-path NO2 transmittance on ``lam`` (nm) for a vertical ``column``
    (molecules cm-2)."""
    lo, xs = no2_cross_section()
    return np.exp(-airmass * column * np.interp(lam, lo, xs, left=0.0, right=0.0))


def o4_column(pressure_hpa=1013.25, temperature_k=288.15, scale_height_km=SCALE_HEIGHT_KM):
    """Vertical O2-O2 column (molecules2 cm-5) of an exponential atmosphere:
    n_O2(0)^2 H / 2."""
    n0 = O2_VMR * pressure_hpa * 100.0 / (BOLTZMANN * temperature_k) * 1e-6    # cm-3
    return n0 ** 2 * scale_height_km * 1e5 / 2.0


def o4_cross_section(frame='air'):
    """O2-O2 collision-induced absorption, Hermans et al. (2011), 298 K, cm5 / molecule2.
    Vacuum wavelengths assumed, as for NO2."""
    x = np.loadtxt(_fetch(O4_URL, O4_FILE, O4_SHA256, 'o4'))
    x = x[np.argsort(x[:, 0])]
    lam = srf.vac_to_air(x[:, 0]) if frame == 'air' else x[:, 0]
    return lam, np.clip(x[:, 1], 0.0, None)


def o4_transmittance(lam, airmass, pressure_hpa=1013.25):
    """Slant-path O2-O2 transmittance on ``lam`` (nm); 1 outside 335-667 nm."""
    lo, xs = o4_cross_section()
    tau = o4_column(pressure_hpa) * np.interp(lam, lo, xs, left=0.0, right=0.0)
    return np.exp(-airmass * tau)


# --- Emod ---------------------------------------------------------------------------

def kasten_young_airmass(sza):
    """Relative optical air mass (Kasten & Young 1989) for SZA in degrees."""
    z = np.asarray(sza, dtype=float)
    return 1.0 / (np.cos(np.radians(z)) + 0.50572 * (96.07995 - z) ** -1.6364)


def f0_on_grid(lam, frame='air'):
    """TSIS-1 HSRS (W m-2 nm-1) bin-averaged onto ``lam`` (nm)."""
    from hypernet import refspec
    lam = np.asarray(lam, dtype=float)
    rw, rf = refspec.load_hsrs(lam.min() - 1.0, lam.max() + 1.0, step=1, frame=frame)
    return _bin_average(rw, rf, lam)


def emod_dir():
    d = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'ref', 'emod')
    os.makedirs(d, exist_ok=True)
    return d


def build_emod(sza, pwv_mm=15.0, ozone_du=300.0, pressure_hpa=1013.25, temperature_k=296.0,
               ozone_temperature_k=293.0, diffuse_airmass=DIFFUSE_AIRMASS, lam_min=380.0,
               lam_max=1000.0, step=0.01, cache=True, cache_dir=None, no2_column=None,
               o4=False):
    """High-resolution model irradiance pieces for one geometry and atmosphere.

    Parameters
    ----------
    sza : float
        Solar zenith angle, degrees; the direct air mass is
        :func:`kasten_young_airmass`.
    pwv_mm, ozone_du, pressure_hpa : float
        Precipitable water (mm), ozone column (DU), surface pressure (hPa).
    temperature_k, ozone_temperature_k : float
        Temperature of the O2/H2O layer, and of the O3 cross-section.
    diffuse_airmass : float
        Effective air mass of the diffuse irradiance.
    lam_min, lam_max, step : float
        The air-wavelength grid, nm (inclusive, regular).
    cache : bool
        Read and write ``<cache_dir>/*.npz``.
    cache_dir : str, optional
        Default ``$OS_COLOR/hypernet/wiggles/ref/emod`` (:func:`emod_dir`).
    no2_column : float, optional
        Vertical NO2 column, molecules cm-2 (:func:`no2_transmittance`).  None (the
        default) leaves NO2 out, as in every result before the tech-note edits.
    o4 : bool
        Include O2-O2 collision-induced absorption (:func:`o4_transmittance`).
        Default False.

    Returns
    -------
    dict
        ``lam``, ``F0`` (W m-2 nm-1, 1 AU), ``T_direct``, ``T_diffuse`` and
        the separate ``T_gas_direct``, ``T_o3_direct``; scalars
        ``airmass_direct``, ``airmass_diffuse``, the inputs, and ``cached``.
        Ed = F0 cos(SZA) (T_direct t_dir + T_diffuse t_diff) once OSOAA's
        smooth direct and diffuse transmittances are multiplied in.
    """
    key = 'emod_sza%.2f_pwv%.1f_o3%.0f_p%.1f_t%.0f_to3%.0f_md%.2f_%.0f-%.0f_%.3f.npz' % (
        sza, pwv_mm, ozone_du, pressure_hpa, temperature_k, ozone_temperature_k,
        diffuse_airmass, lam_min, lam_max, step)
    if no2_column is not None or o4:          # the default key is unchanged
        key = key.replace('.npz', '_no2%.3g_o4%d.npz' % (no2_column or 0.0, bool(o4)))
    path = os.path.join(cache_dir or emod_dir(), key)
    if cache and os.path.exists(path):
        d = dict(np.load(path))
        out = {k: (v.item() if v.ndim == 0 else v) for k, v in d.items()}
        out['cached'] = True
        return out
    n = int(round((lam_max - lam_min) / step)) + 1
    lam = lam_min + step * np.arange(n)
    m_dir = float(kasten_young_airmass(sza))
    out = dict(lam=lam, F0=f0_on_grid(lam), airmass_direct=m_dir,
               airmass_diffuse=float(diffuse_airmass), sza=float(sza), pwv_mm=float(pwv_mm),
               ozone_du=float(ozone_du), pressure_hpa=float(pressure_hpa))
    for tag, m in (('direct', m_dir), ('diffuse', float(diffuse_airmass))):
        tg = gas_transmittance(lam, m, pwv_mm, pressure_hpa, temperature_k)
        to = ozone_transmittance(lam, m, ozone_du, ozone_temperature_k)
        if no2_column is not None:
            to = to * no2_transmittance(lam, m, no2_column)
        if o4:
            to = to * o4_transmittance(lam, m, pressure_hpa)
        out['T_' + tag] = tg * to
        if tag == 'direct':
            out['T_gas_direct'], out['T_o3_direct'] = tg, to
    if cache:
        tmp = '%s.%d.tmp.npz' % (path, os.getpid())     # parallel workers may build the same entry
        np.savez(tmp, **out)
        os.replace(tmp, path)
    out['cached'] = False
    return out


# --- the Emod cache (Phase 2 task 5) --------------------------------------------------

#: The cache grid (Setup Q9): SZA in 5 deg bins, water vapour snapped to these
#: columns (mm), ozone and pressure fixed.  Gate G1 found the srf correction
#: insensitive to SZA +- 10 deg and water vapour x 0.5-3, so this is generous.
SZA_STEP = 5.0
SZA_RANGE = (0.0, 85.0)
PWV_GRID = (7.5, 15.0, 30.0)
OZONE_FIXED = 300.0
PRESSURE_FIXED = 1013.25
#: Diffuse fraction of Ed used to weight T_direct and T_diffuse in the model
#: spectrum (clear sky).  Only the line shapes matter to the interpolation
#: (the measured/model ratio absorbs the broad level), and they depend on it
#: weakly.
DIFFUSE_FRACTION = 0.15

_EMOD_MEM = {}
_CONV_MEM = {}
CONV_CACHE_SIZE = 64
EXACT_CACHE_SIZE = 8


def snap(sza, pwv_mm=15.0):
    """The cache-grid point for (sza, pwv): SZA to the nearest 5 deg (clipped to
    0-85), water vapour to the nearest of :data:`PWV_GRID` in log."""
    s = float(np.clip(SZA_STEP * np.round(float(sza) / SZA_STEP), *SZA_RANGE))
    g = np.asarray(PWV_GRID)
    w = float(g[np.argmin(np.abs(np.log(g) - np.log(max(float(pwv_mm), 1e-3))))])
    return s, w


def emod_for(sza, pwv_mm=15.0, ozone_du=None, pressure_hpa=None,
             diffuse_fraction=DIFFUSE_FRACTION, cache_dir=None, builder=None, pwv_exact=False):
    """The model irradiance for a sequence, from the nearest cache-grid entry.

    Parameters
    ----------
    sza : float
        Solar zenith angle, deg (snapped to 5 deg bins).
    pwv_mm : float
        Water vapour column, mm (snapped to :data:`PWV_GRID`).
    ozone_du, pressure_hpa : float, optional
        Accepted for the interface; the grid fixes them at 300 DU and
        1013.25 hPa (Setup Q9), and the values used are returned.
    diffuse_fraction : float
        Weight of ``T_diffuse`` in the model spectrum.
    cache_dir : str, optional
        Where :func:`build_emod` stores its npz (default :func:`emod_dir`).
    builder : callable, optional
        Replaces :func:`build_emod` (tests).
    pwv_exact : bool
        Use ``pwv_mm`` as given (to 0.01 mm) instead of snapping it, e.g. a column
        from :func:`fit_pwv`.  The SZA is still snapped.  Nothing is written to disk,
        and only the last :data:`EXACT_CACHE_SIZE` such entries stay in memory.

    Returns
    -------
    dict
        ``lam``, ``E`` = F0 [(1 - f_d) T_direct + f_d T_diffuse] (W m-2 nm-1,
        a model *shape*: no cos(SZA) or aerosol), the ``build_emod`` arrays,
        and ``sza_bin``, ``pwv_bin``, ``ozone_du``, ``pressure_hpa``,
        ``diffuse_fraction``, ``key``.  The same object is returned for every
        call in the same bin (in-memory cache); a miss builds it (or reads
        ``build_emod``'s disk cache under ``ref/emod/``).  Usable directly as
        ``emod=`` in :func:`hypernet.edinterp.interpolate_ed_to_l`.
    """
    s, w = snap(sza, pwv_mm)
    if pwv_exact:
        w = round(float(pwv_mm), 2)
        if not np.isfinite(w) or w <= 0:
            raise ValueError('pwv_exact needs a positive pwv_mm (got %r)' % pwv_mm)
    key = ('emod_exact' if pwv_exact else 'emod', s, w, OZONE_FIXED, PRESSURE_FIXED,
           float(diffuse_fraction), cache_dir or '')
    if key in _EMOD_MEM:
        return _EMOD_MEM[key]
    build = builder or build_emod
    kw = dict(cache=False) if pwv_exact else {}
    e = _model_entry(build(s, pwv_mm=w, ozone_du=OZONE_FIXED, pressure_hpa=PRESSURE_FIXED,
                           cache_dir=cache_dir, **kw), diffuse_fraction)
    e.update(sza_bin=s, pwv_bin=w, ozone_du=OZONE_FIXED, pressure_hpa=PRESSURE_FIXED, key=key,
             pwv_exact=bool(pwv_exact))
    _EMOD_MEM[key] = e
    exact = [k for k in _EMOD_MEM if k[0] == 'emod_exact']
    for k in exact[:-EXACT_CACHE_SIZE]:
        del _EMOD_MEM[k]
    return e


def _model_entry(built, diffuse_fraction):
    """A ``build_emod`` output plus the model spectrum ``E``."""
    e = dict(built)
    fd = float(diffuse_fraction)
    e['E'] = e['F0'] * ((1.0 - fd) * e['T_direct'] + fd * e['T_diffuse'])
    e['diffuse_fraction'] = fd
    return e


#: Default 1-sigma uncertainties of the Emod inputs (Phase 2 task 7): SZA from
#: the 5 deg binning (uniform, 2.5/sqrt(3)); water vapour unknown to a factor
#: 1 + pwv_rel = 1.5 (sigma of ln PWV = ln 1.5; the cache snaps by factors of
#: 2); ozone 10 %.
EMOD_UNC = dict(sza_deg=2.5 / np.sqrt(3.0), pwv_rel=0.5, ozone_rel=0.10)


def emod_perturbations(entry, unc=None, cache_dir=None, builder=None):
    """One-sided finite-difference perturbations of an :func:`emod_for` entry,
    for the linearised Emod term of the uncertainty (task 7).

    Returns a list of ``(name, alt_entry, factor)``: Ed computed with
    ``alt_entry`` minus Ed with ``entry``, times ``factor``, is the 1-sigma
    change in Ed for that input.  SZA uses the next 5 deg bin, water vapour
    the next PWV_GRID column (for a ``pwv_exact`` entry, 1.25 x its own column),
    ozone a +30 DU build at the same bin.  With a column from :func:`fit_pwv`, pass
    its relative error as ``unc=dict(pwv_rel=...)``.  Inputs
    with a zero uncertainty are skipped.
    """
    unc = dict(EMOD_UNC, **(unc or {}))
    build = builder or build_emod
    s, w, fd = entry['sza_bin'], entry['pwv_bin'], entry['diffuse_fraction']
    exact = bool(entry.get('pwv_exact'))
    out = []
    if unc['sza_deg'] > 0:
        s2 = s + SZA_STEP if s + SZA_STEP <= SZA_RANGE[1] else s - SZA_STEP
        alt = emod_for(s2, w, diffuse_fraction=fd, cache_dir=cache_dir, builder=builder,
                       pwv_exact=exact)
        out.append(('sza', alt, unc['sza_deg'] / abs(s2 - s)))
    if unc['pwv_rel'] > 0:
        g = list(PWV_GRID)
        w2 = 1.25 * w if exact else g[g.index(w) + 1] if w != g[-1] else g[-2]
        alt = emod_for(s, w2, diffuse_fraction=fd, cache_dir=cache_dir, builder=builder,
                       pwv_exact=exact)
        w2 = alt['pwv_bin']
        out.append(('pwv', alt, np.log1p(unc['pwv_rel']) / abs(np.log(w2 / w))))
    if unc['ozone_rel'] > 0:
        d = 30.0
        alt = _model_entry(build(s, pwv_mm=w, ozone_du=OZONE_FIXED + d,
                                 pressure_hpa=PRESSURE_FIXED, cache_dir=cache_dir), fd)
        alt['key'] = ('emod_o3', s, w, OZONE_FIXED + d, fd, cache_dir or '')
        out.append(('ozone', alt, unc['ozone_rel'] * OZONE_FIXED / d))
    return out


def emod_on_grid(entry, grid, srf):
    """``entry['E']`` through ``srf`` at ``grid`` (Emod_X of plan §3), cached per
    (Emod entry, grid, SRF).  ``srf``: an SRFModel, constant or per-pixel
    array (anything :func:`hypernet.srf.srf_key` can key; a plain callable is
    computed but not cached)."""
    from hypernet import srf as srfmod
    grid = np.asarray(grid, dtype=float)
    k = srfmod.srf_key(srf)
    key = None if k is None else (entry.get('key'), hash(grid.tobytes()), k)
    if key is not None and key in _CONV_MEM:
        return _CONV_MEM[key]
    out = srfmod.convolve_to_grid(entry['lam'], entry['E'], grid, srf)
    out.setflags(write=False)
    if key is not None:
        _CONV_MEM[key] = out
        while len(_CONV_MEM) > CONV_CACHE_SIZE:
            _CONV_MEM.pop(next(iter(_CONV_MEM)))
    return out


def clear_memory_cache():
    """Drop the in-memory Emod entries and convolutions (the disk cache stays)."""
    _EMOD_MEM.clear()
    _CONV_MEM.clear()


# --- water vapour from the measured irradiance (L1A prompts task 9) -------------------

#: The water bands fitted jointly, nm (Setup #0 Q&A 5).
PWV_BANDS = ((715.0, 735.0), (810.0, 840.0), (925.0, 965.0))
#: Columns at which the model is computed, mm.
PWV_NODES = (2.5, 5.0, 8.0, 12.0, 17.0, 23.0, 31.0, 43.0, 60.0)
#: A fit fails above this relative error, or if the 936 / 820 nm ratio of the columns from
#: each band alone is off PWV_BAND_RATIO by more than this factor.
PWV_MAX_ERR, PWV_MAX_BAND_RATIO = 0.15, 1.30
#: The usual 936 / 820 nm ratio: the median of the clear calibration-half sequences
#: (``hypernet.wiggles.l1a_pwv``; JXP, Q&A Task 9).  936 nm asks for more water than 820 nm
#: everywhere, so a test against 1 rejected the humid days.
PWV_BAND_RATIO = 1.24
#: Where the product uses linear interpolation if there is no fitted column, nm.
WATER_REGIONS = ((700.0, 745.0), (785.0, 845.0), (890.0, 1000.0))
#: Floor of the per-pixel error, as a fraction of the band's highest level: the single-
#: layer model is no better than this, and it keeps one band from ruling the fit.
PWV_MODEL_ERR = 0.01


def pwv_model(sza, srf, bands=PWV_BANDS, nodes=PWV_NODES, pad=1.5, step=0.1,
              diffuse_fraction=DIFFUSE_FRACTION, builder=None):
    """The model irradiance through ``srf`` in each band, as a smooth function of water.

    ``build_emod`` at the exact ``sza`` and each of ``nodes`` (mm), convolved onto a fine
    grid; ln of the result is a cubic spline in sqrt(PWV).

    Returns
    -------
    list of callable
        One ``f(pwv_mm, lam)`` per band.
    """
    from scipy.interpolate import RectBivariateSpline
    build = builder or build_emod
    grids = [np.arange(lo - pad, hi + pad + step / 2, step) for lo, hi in bands]
    g = np.concatenate(grids)
    out = []
    for w in nodes:
        e = _model_entry(build(float(sza), pwv_mm=float(w), cache=False), diffuse_fraction)
        out.append(np.log(srf_convolve(e, g, srf)))
    out = np.array(out)
    fns, k = [], 0
    for gr in grids:
        s = RectBivariateSpline(np.sqrt(nodes), gr, out[:, k:k + gr.size], s=0)
        fns.append(lambda w, lam, s=s: np.exp(s(np.sqrt(w), lam, grid=False)))
        k += gr.size
    return fns


def srf_convolve(entry, grid, srf):
    """``entry['E']`` through ``srf`` on ``grid`` (no caching of the result)."""
    from hypernet import srf as srfmod
    return srfmod.convolve_to_grid(entry['lam'], entry['E'], grid, srf)


def fit_pwv(wav, irradiance, sza, srf, err=None, bands=PWV_BANDS, max_shift=0.5, model=None):
    """Effective precipitable water (mm) from the water bands of a measured irradiance.

    One column is fitted to all ``bands``, each with its own linear continuum and a small
    wavelength shift.  Then each band is fitted alone, as a check.  Under cloud the light
    path is not the model's, so the column is an effective one.

    Parameters
    ----------
    wav, irradiance : array (n,)
        E on its own grid (nm, air).
    sza : float
        Solar zenith angle, deg (used exactly).
    srf : SRFModel, float or callable
        The E channel's SRF.
    err : array (n,), optional
        1-sigma error of ``irradiance``; :data:`PWV_MODEL_ERR` is added in quadrature.
    bands : sequence of (lo, hi)
        Bands, nm.  A band the spectrum does not cover is left out.
    max_shift : float
        Bound on the shift of each band, nm.
    model : list of callable, optional
        From :func:`pwv_model` (saves time when one model serves several spectra).

    Returns
    -------
    dict
        ``pwv`` (mm), ``pwv_err`` (scaled by the residuals), ``rel_err``, ``chi2_nu``,
        ``rms`` (relative residual), ``shifts`` (nm per band), ``pwv_bands`` (each band
        alone, NaN if not fitted), ``ok`` and ``flags``: ``no_data``, ``fit_failed``,
        ``uncertain`` (rel_err > :data:`PWV_MAX_ERR`), ``at_limit`` (an end of
        :data:`PWV_NODES`), ``bands_disagree`` (936 / 820 nm further from
        :data:`PWV_BAND_RATIO` than a factor :data:`PWV_MAX_BAND_RATIO`).
    """
    from scipy.optimize import least_squares
    wav, E = np.asarray(wav, float), np.asarray(irradiance, float)
    if wav.ndim != 1 or E.shape != wav.shape:
        raise ValueError('wav and irradiance must be 1-D and the same length')
    sig = np.zeros(E.size) if err is None else np.asarray(err, float)
    data = []
    for k, (lo, hi) in enumerate(bands):
        m = (wav >= lo) & (wav <= hi) & np.isfinite(E) & (E > 0) & np.isfinite(sig)
        if m.sum() >= 15 and wav.min() < lo and wav.max() > hi:
            x, y = wav[m], E[m]
            e = np.hypot(sig[m], PWV_MODEL_ERR * y.max())
            data.append((k, x, y, e, (x - x.mean()) / (0.5 * (hi - lo))))
    out = dict(pwv=np.nan, pwv_err=np.nan, rel_err=np.nan, chi2_nu=np.nan, rms=np.nan,
               shifts=[np.nan] * len(bands), pwv_bands=[np.nan] * len(bands), ok=False)
    if not data:
        return dict(out, flags=['no_data'])
    fns = model if model is not None else pwv_model(sza, srf, bands)
    lo, hi = np.sqrt(PWV_NODES[0]), np.sqrt(PWV_NODES[-1])

    def fit(use):
        def resid(p, full=False):
            r, rel = [], []
            for d, (k, x, y, e, u) in zip(p[1:], use):
                M = fns[k](p[0] ** 2, x - d)
                A = np.column_stack([M, M * u]) / e[:, None]
                c = np.linalg.lstsq(A, y / e, rcond=None)[0]
                r.append(y / e - A @ c)
                rel.append(r[-1] * e / y)
            return np.concatenate(rel if full else r)
        g = np.linspace(lo, hi, 12)[1:-1]
        s0 = min(g, key=lambda s: np.sum(resid(np.r_[s, np.zeros(len(use))]) ** 2))
        f = least_squares(resid, np.r_[s0, np.zeros(len(use))],
                          bounds=(np.r_[lo, [-max_shift] * len(use)],
                                  np.r_[hi, [max_shift] * len(use)]), x_scale=np.r_[
                                      1.0, [0.1] * len(use)])
        n = sum(x.size for _, x, *_ in use) - 3 * len(use) - 1
        chi2 = 2 * f.cost / n
        with np.errstate(all='ignore'):
            try:
                v = np.linalg.inv(f.jac.T @ f.jac)[0, 0] * chi2
            except np.linalg.LinAlgError:
                v = np.nan
        return (f.x[0] ** 2, 2 * f.x[0] * np.sqrt(v), chi2,
                float(np.sqrt(np.mean(resid(f.x, True) ** 2))), f.x[1:])
    try:
        w, e, chi2, rms, sh = fit(data)
        for d in data:
            out['pwv_bands'][d[0]] = float(fit([d])[0]) if len(data) > 1 else float(w)
    except Exception:
        return dict(out, flags=['fit_failed'])
    for d, s in zip(data, sh):
        out['shifts'][d[0]] = float(s)
    out.update(pwv=float(w), pwv_err=float(e), rel_err=float(e / w), chi2_nu=float(chi2), rms=rms)
    flags = []
    if not np.isfinite(e) or e / w > PWV_MAX_ERR:
        flags.append('uncertain')
    if w < 1.02 * PWV_NODES[0] or w > 0.98 * PWV_NODES[-1]:
        flags.append('at_limit')
    if len(bands) == 3:
        a, b = out['pwv_bands'][1:]
        if (np.isfinite(a) and np.isfinite(b) and
                abs(np.log(b / a / PWV_BAND_RATIO)) > np.log(PWV_MAX_BAND_RATIO)):
            flags.append('bands_disagree')
    return dict(out, ok=not flags, flags=flags)
