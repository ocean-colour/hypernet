"""The public v2.1 calibration files against ``lab_wl_coefs.csv`` (Tier 2: needs
``$OS_COLOR/WATERHYPERNET/cal_v2.1``, ``python -m hypernet.wiggles.phase0b_calfiles --fetch``).
"""
import os

import pytest

from hypernet import labcal
from hypernet.wiggles import phase0b_calfiles as cf

pytestmark = pytest.mark.skipif(not all(os.path.exists(p) for _, _, p in cf.files()),
                                reason='requires the public v2.1 cal files')


def test_files_are_the_pinned_ones():
    assert all(cf.sha256(p) == cf.SHA256[os.path.basename(p)] for _, _, p in cf.files())


def test_coefficients_are_the_lab_ones():
    """Every wavelength polynomial is one lab epoch's, and the latest is the epoch the
    processor uses, for E and L."""
    lab = labcal.load_wl_coefs()
    for sn, k, p in cf.files():
        _, rows, _, _ = cf.inspect(sn, k, p, lab)
        assert all(r['lab_epoch_match'] for r in rows), (sn, k)
        assert labcal.PROCESSOR_EPOCH[sn]['epoch'] in rows[-1]['lab_epoch_match'].split(',')
        assert rows[-1]['wavpix_vs_grid_for'] == 0
