"""Metrics of the wiggles in rho_w: second differences near and away from spectral lines.

The same functions score the Phase 1 twin and the Phase 3 data, so a measured reduction and
its prediction refer to the same pixels.

- :func:`second_difference`: rho_w'' = [rho(l + h) - 2 rho(l) + rho(l - h)] / h^2.
- :func:`line_mask`, :func:`region_mask`: pixels near lines, or inside wavelength regions.
- :func:`gate_masks`: the pixels gate G3 scores (Q&A "Setup #0b" and "Task 12").
- :func:`rms_in_out`: rms inside and outside, and the observable excess
  sqrt(rms_in^2 - rms_out^2), which needs no truth.
- :func:`corr_with_ed`: the correlation of rho_w'' with Ed''/Ed.

rho_w'' does not depend on a spectrally flat offset, so it is the same for ``reflectance`` and
``reflectance_nosc``.
"""
import numpy as np

from hypernet.emod import WATER_REGIONS

#: The ten lines of plan section 2.3 (nm, air).
LINES10 = {'Ca K': 393.37, 'Ca H': 396.85, 'G band': 430.79, 'H beta': 486.13, 'Mg b': 517.27,
           'Na D': 589.29, 'H alpha': 656.28, 'O2 B': 687.0, 'O2 A': 760.6, 'H2O': 936.5}
#: What gate G3 scores: these five together, and Ca H/K separately.
SOLAR5 = ('G band', 'H beta', 'Mg b', 'Na D', 'H alpha')
CA_HK = ('Ca K', 'Ca H')
#: Left out of every scored pixel set, with ``PAD`` on each side.
O2_REGIONS = ((755.0, 775.0), (684.0, 700.0))
EXCLUDED = tuple(WATER_REGIONS) + O2_REGIONS
PAD = 2.0
HALF = 5.0
BAND = (400.0, 900.0)
CORR_BAND = (400.0, 700.0)


def second_difference(wave, y, h=1.0, edges='nan'):
    """[y(l + h) - 2 y(l) + y(l - h)] / h^2 on ``wave``, y linear between pixels.

    Within ``h`` of either end there is no such difference: NaN (``edges='nan'``), or y held
    constant outside the grid (``edges='hold'``, as Phase 1 did).
    """
    wave, y = np.asarray(wave, float), np.asarray(y, float)
    d = (np.interp(wave + h, wave, y) - 2 * y + np.interp(wave - h, wave, y)) / h ** 2
    if edges == 'nan':
        d[(wave - h < wave[0]) | (wave + h > wave[-1])] = np.nan
    elif edges != 'hold':
        raise ValueError("edges must be 'nan' or 'hold'")
    return d


def line_mask(wave, lines=None, half=HALF):
    """Pixels within ``half`` nm of any of ``lines`` (names in :data:`LINES10`, or nm)."""
    wave = np.asarray(wave, float)
    m = np.zeros(wave.size, bool)
    for x in (LINES10 if lines is None else lines):
        m |= np.abs(wave - (LINES10[x] if isinstance(x, str) else float(x))) <= half
    return m


def region_mask(wave, regions, pad=0.0):
    """Pixels inside any (lo, hi) of ``regions``, widened by ``pad`` nm on each side."""
    wave = np.asarray(wave, float)
    m = np.zeros(wave.size, bool)
    for lo, hi in regions:
        m |= (wave >= lo - pad) & (wave <= hi + pad)
    return m


def gate_masks(wave, half=HALF):
    """The pixels of gate G3: dict of ``solar`` (the five lines), ``cahk`` and ``away``.

    ``half`` is the half-width of the line windows, nm (gate G3: :data:`HALF`, 5 nm).
    ``away`` is 400-900 nm, more than ``half`` from each of the ten lines.  The water and O2
    regions are out of all three.
    """
    wave = np.asarray(wave, float)
    use = ~region_mask(wave, EXCLUDED, PAD)
    band = (wave >= BAND[0]) & (wave <= BAND[1])
    return dict(solar=line_mask(wave, SOLAR5, half) & use & band,
                cahk=line_mask(wave, CA_HK, half) & use,
                away=~line_mask(wave, half=half) & use & band)


def rms(x):
    """Root mean square of the finite values (NaN if there are none)."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return float(np.sqrt(np.mean(x ** 2))) if x.size else np.nan


def excess(rms_in, rms_out):
    """sqrt(rms_in^2 - rms_out^2), 0 where negative."""
    return np.sqrt(np.maximum(np.square(rms_in) - np.square(rms_out), 0.0))


def rms_in_out(d2, inside, outside):
    """(rms inside, rms outside, observable excess) of ``d2``."""
    a, b = rms(np.asarray(d2)[inside]), rms(np.asarray(d2)[outside])
    return a, b, float(excess(a, b))


def corr_with_ed(wave, d2, ed, h=1.0, band=CORR_BAND):
    """Correlation of ``d2`` (rho_w'') with Ed''/Ed over ``band``."""
    wave = np.asarray(wave, float)
    x = second_difference(wave, ed, h) / ed
    m = (wave >= band[0]) & (wave <= band[1]) & np.isfinite(x) & np.isfinite(d2)
    return float(np.corrcoef(np.asarray(d2)[m], x[m])[0, 1])
