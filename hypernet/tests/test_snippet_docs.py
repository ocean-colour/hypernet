"""The documentation of the snippet: every argument has its own typed line in the
docstrings, and ``docs/wiggles_interpolate.md`` agrees with the code and tables."""
import contextlib
import inspect
import io
import os
import re

import numpy as np
import pytest

from hypernet import edinterp, srftable
from hypernet.snippets import interpolate_wav_srf as snip
from hypernet.tests.test_snippets import needs_fields

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PAGE = os.path.join(ROOT, 'docs', 'wiggles_interpolate.md')
CLS = snip.InterpolationWavSRF
FUNCTIONS = [f for _, f in inspect.getmembers(snip, inspect.isfunction)
             if f.__module__ == snip.__name__]
FUNCTIONS += [getattr(CLS, k) for k in vars(CLS) if inspect.isfunction(getattr(CLS, k))]


def _page():
    with open(PAGE, encoding='utf-8') as fh:
        return fh.read()


def _section(doc, name):
    """The ``name`` section of a numpydoc docstring ('' if absent)."""
    m = re.search(r'^%s\n-+\n(.*?)(?=^\S[^\n]*\n-+\n|\Z)' % name, doc, re.S | re.M)
    return m.group(1) if m else ''


@pytest.mark.parametrize('f', FUNCTIONS, ids=lambda f: f.__qualname__)
def test_every_input_and_output_has_its_own_typed_line(f):
    doc = inspect.getdoc(f)
    sig = inspect.signature(f)
    star = {inspect.Parameter.VAR_POSITIONAL: '*', inspect.Parameter.VAR_KEYWORD: '**'}
    want = [star.get(p.kind, '') + n for n, p in sig.parameters.items() if n != 'self']
    got = re.findall(r'^(\*{0,2}\w+) : \S', _section(doc, 'Parameters'), re.M)
    assert got == want
    if f.__name__ != '__init__':
        assert re.match(r'\S', _section(doc, 'Returns'))


def test_every_attribute_is_documented():
    names = re.findall(r'^(\w+) : \S', _section(inspect.getdoc(CLS), 'Attributes'), re.M)
    assert set(names) == {k for k in vars(CLS()) if k in inspect.getsource(CLS.__init__)
                          and k != 'prop'}


def test_the_processor_time_must_be_converted_as_documented():
    """``acquisition_time`` is in Unix seconds; the documented conversion works."""
    t = np.uint32(1756116900)                                # 2025-08-25T10:15
    expr = 'np.datetime64(int(dataset_l1b_irr["acquisition_time"].values[0]), "s")'
    assert expr in snip.__doc__ and expr in _page()
    assert srftable.method_for('HYPSTAR_122304', np.datetime64(int(t), 's')) == 'srf'
    with pytest.raises(KeyError):
        srftable.method_for('HYPSTAR_122304', t)


def test_the_table_method_is_not_always_choose_method():
    """Why the page says to pass ``method`` with the table's SRFs: 122302."""
    a, b = (srftable.srf_for('HYPSTAR_122302', c, '2025-08-25') for c in ('E', 'Ld'))
    assert srftable.method_for('HYPSTAR_122302', '2025-08-25') == 'srf'
    assert edinterp.choose_method(a, b) == 'linear'


def test_instrument_table_of_the_page():
    rows = re.findall(r'^\| (\d{6}) \| (\w{3} \d{4}) \| (\S+) nm \| `(\w+)` \|$', _page(), re.M)
    got = {(i, d, float(x.replace('−', '-')), m) for i, d, x, m in rows}
    t = srftable.load_srf_table()
    e = t[t['channel'] == 'E']
    want = {(r['instrument'][-6:], r['valid_from'].strftime('%b %Y'),
             round(r['delta_fwhm'], 2), r['method']) for _, r in e.iterrows()}
    assert got == want and len(rows) == len(e)


def test_results_table_of_the_page():
    """The held-out scores are those of the technical note."""
    with open(os.path.join(ROOT, 'reports', 'wiggles_technical_note.md'), encoding='utf-8') as fh:
        note = fh.read()
    rows = re.findall(r'^\| (\d{6}) \| (\d+) \| (\d+) % \| (\d+)–(\d+) % \|$', _page(), re.M)
    assert len(rows) == 3
    for i, n, x, lo, hi in rows:
        assert '| %s | %s | **%s %%** (%s-%s) |' % (i, n, x, lo, hi) in note


def test_the_linear_bands_of_the_page():
    text = ' '.join(_page().split())
    assert edinterp.LINEAR_WATER == ((700.0, 745.0), (785.0, 845.0), (888.0, np.inf))
    assert edinterp.LINEAR_O2 == ((681.0, 700.0), (755.0, 775.0)) and edinterp.BLEND_NM == 3.0
    assert '700–745, 785–845 and above 888 nm' in text and '681–700 and 755–775 nm' in text


@needs_fields
def test_the_example_of_the_page_prints_what_it_says():
    page = _page()
    code = [b for b in re.findall(r'```python\n(.*?)```', page, re.S) if 'hypstar_grids' in b]
    said = re.search(r'It prints:\n\n```text\n(.*?)```', page, re.S).group(1)
    assert len(code) == 1
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(compile(code[0], PAGE, 'exec'), {})
    assert out.getvalue() == said


def test_the_page_is_in_the_toctree():
    with open(os.path.join(ROOT, 'docs', 'index.md'), encoding='utf-8') as fh:
        assert re.search(r'^wiggles_interpolate$', fh.read(), re.M)
