"""The files the docs page tells a processor maintainer to copy are enough on their own."""
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

CLASS = """
import os, sys, numpy as np, hypernet
assert os.path.realpath(hypernet.__file__).startswith(os.path.realpath(sys.argv[1]))
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF
w = np.arange(400.0, 700.0, 0.5)
lam = np.arange(380.0, 720.0, 0.02)
sky = (lam, 1 + 0.1 * np.sin(lam))
for inst, method in (('HYPSTAR_122304', 'srf'), ('HYPSTAR_122305', 'linear')):
    m = InterpolationWavSRF(srf_inputs=True)
    m.setup(40.0, 'w', w, inst, '2025-08-25', emod=sky)
    assert m.method == method
    assert np.isfinite(m.meas_function(w[4:-4] + 0.2, w, 1 + 0 * w)).all()
from hypernet import emod, refspec                          # imported when a model is built
"""
NEW = """
from hypernet import new_instrument, srfcal
assert srfcal.load_window_pattern()
"""


def _listed():
    with open(os.path.join(ROOT, 'docs', 'wiggles_interpolate.md'), encoding='utf-8') as fh:
        return [b.split() for b in re.findall(r'```text\n((?:hypernet/\S+\n)+)```', fh.read())]


def _run(files, code, tmp):
    for f in files:
        os.makedirs(os.path.dirname(os.path.join(tmp, f)), exist_ok=True)
        shutil.copy(os.path.join(ROOT, f), os.path.join(tmp, f))
    p = subprocess.run([sys.executable, '-c', code, tmp], cwd=tmp, capture_output=True, text=True,
                       env=dict(os.environ, PYTHONPATH=tmp))
    assert p.returncode == 0, p.stderr[-1500:]


def test_the_listed_files_are_enough(tmp_path):
    first, more = _listed()
    assert len(first) == 10 and len(more) == 4
    _run(first, CLASS, str(tmp_path))
    _run(more, NEW, str(tmp_path))


def test_the_reply_lists_the_same_files():
    with open(os.path.join(ROOT, 'correspondence', 'wiggles_reply_l1a.txt'), encoding='utf-8') as fh:
        got = re.findall(r'^  (hypernet/\S+)', fh.read(), re.M)
    assert got == sum(_listed(), [])
