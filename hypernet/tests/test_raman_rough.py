"""The Raman source of ``note2_raman_rough``: excitation is mapped to the right emission."""
import numpy as np
import pytest

from hypernet import refspec
from hypernet.wiggles import note2_raman_rough as nr


@pytest.mark.skipif(not refspec.hsrs_available(), reason='HSRS not downloaded')
def test_raman_source_covers_and_is_smooth():
    lam, s = nr.raman_source()
    assert lam[0] < 380.0 and lam[-1] > 715.0 and np.isfinite(s).all()
    # the Raman band smears the solar lines: no 1 nm structure deeper than a few %
    m = (lam > 480) & (lam < 500)
    x = np.arange(481, 499, 0.5)
    y = np.interp(x, lam[m], s[m])
    assert np.max(np.abs(y / np.convolve(y, np.ones(9) / 9, 'same')[4:-4].mean() - 1)) < 0.2


def test_raman_shift_maps_excitation_to_emission(monkeypatch):
    # a flat spectrum with one deep, narrow line at 400 nm (vacuum = air here)
    def fake(wmin, wmax, frame='air', step=5):
        w = np.arange(wmin, wmax, 0.005)
        # flat in photons per cm-1, which the source works in
        return w, (1.0 - 0.9 * np.exp(-0.5 * ((w - 400.0) / 0.02) ** 2)) / w ** 3
    monkeypatch.setattr(nr.refspec, 'load_hsrs', fake)
    lam, s = nr.raman_source(bands=((3400.0, 20.0, 1.0),), lo=420.0, hi=500.0)
    expect = 1e7 / (1e7 / 400.0 - 3400.0)                   # 463.0 nm
    assert abs(lam[np.argmin(s)] - expect) < 0.05
