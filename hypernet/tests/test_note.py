"""The technical note against its tables, and the pieces it rests on (L1A prompts, task 20b)."""
import os

import numpy as np
import pytest

from hypernet import edinterp, emod
from hypernet.wiggles import note_check, note_uncertainty


def test_note_agrees_with_tables():
    fails, n = note_check.check()
    assert not fails, fails
    assert n[0] > 30 and n[1] > 30


def test_a_changed_number_is_caught(tmp_path, monkeypatch):
    text = open(note_check.NOTE).read()
    p = os.path.join(os.path.dirname(note_check.NOTE), 'x.md')     # same folder; never written
    changed = tmp_path / 'x.md'
    changed.write_text(text.replace('| 122302 | 30 | 64 %', '| 122302 | 30 | 74 %'))
    real = open
    monkeypatch.setattr(note_check, 'NOTE', p)
    monkeypatch.setattr(note_check, 'open', lambda f, *a: real(changed if f == p else f, *a),
                        raising=False)
    assert [w for w, _ in note_check.check()[0]] == ['Table 4']


def test_budget_total_and_linear_bands():
    b = note_check.csv('note_uncertainty')
    x = b[b['band'] == 'five solar lines']
    assert (x['total'] < x['correction']).all()                  # the claim of the note
    lin = b[b['band'].str.contains('linear')]
    assert (lin[['srf_E', 'srf_L', 'emod', 'fine']] < 1e-3).all().all() and (lin['not_applied'] > 0).all()


def test_axes_rebuild_the_covariance():
    rng = np.random.default_rng(0)
    a = rng.normal(size=(3, 3))
    d = note_uncertainty.axes(a @ a.T)
    assert np.allclose(d.T @ d, a @ a.T)
    g = note_uncertainty.GRID
    m = note_uncertainty.bands(g)
    assert not (m['five solar lines'] & (edinterp.linear_share(g, edinterp.LINEAR_O2) > 0)).any()


def test_emod_cache_is_written_whole(tmp_path, monkeypatch):
    """A worker that dies while writing must not leave a half-written cache file."""
    monkeypatch.setattr(emod, 'f0_on_grid', lambda lam: np.ones(lam.size))
    monkeypatch.setattr(emod, 'gas_transmittance', lambda lam, *a: np.ones(lam.size))
    monkeypatch.setattr(emod, 'ozone_transmittance', lambda lam, *a: np.ones(lam.size))
    kw = dict(pwv_mm=15.0, ozone_du=300.0, cache_dir=str(tmp_path))

    def broken(path, **k):
        with open(path, 'wb') as f:
            f.write(b'half')
        raise KeyboardInterrupt
    with monkeypatch.context() as c:
        c.setattr(emod.np, 'savez', broken)
        with pytest.raises(KeyboardInterrupt):
            emod.build_emod(30.0, **kw)
    assert not emod.build_emod(30.0, **kw)['cached']
    assert emod.build_emod(30.0, **kw)['cached']
