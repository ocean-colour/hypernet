"""The second solar reference: the IAG solar flux atlas (tech-note edits, prompt 4)."""
import os

import numpy as np
import pytest

from hypernet import refspec

needs_iag = pytest.mark.skipif(not (os.path.exists(refspec.iag_path()) and
                                    refspec.hsrs_available()),
                               reason='IAG atlas or HSRS not downloaded')


@needs_iag
def test_iag_grid_and_lines():
    lam, f = refspec.load_iag(580.0, 600.0, step=0.005, frame='air')
    assert np.all(np.diff(lam) > 0) and abs(np.diff(lam).mean() - 0.005) < 1e-6
    assert 0.9 < np.nanmedian(f) < 1.02                    # continuum-normalised
    # Na D2 and D1 minima in air (588.995, 589.592 nm) within 0.005 nm
    for c in (588.995, 589.592):
        m = (lam > c - 0.1) & (lam < c + 0.1)
        assert abs(lam[m][np.argmin(f[m])] - c) < 0.005


@needs_iag
def test_iag_frames_differ_by_air_index():
    a = refspec.load_iag(650.0, 660.0, frame='air')
    v = refspec.load_iag(650.0, 660.0, frame='vac')
    # H-alpha: 656.28 nm in air, 656.46 nm in vacuum
    ka = a[0][(a[0] > 656.1) & (a[0] < 656.5)][np.argmin(a[1][(a[0] > 656.1) & (a[0] < 656.5)])]
    kv = v[0][(v[0] > 656.3) & (v[0] < 656.7)][np.argmin(v[1][(v[0] > 656.3) & (v[0] < 656.7)])]
    assert abs((kv - ka) - 0.181) < 0.005
    with pytest.raises(ValueError):
        refspec.load_iag(650.0, 660.0, frame='bad')
