"""Check ``reports/wiggles_technical_note.md`` against the committed tables (L1A prompts, 20b).

1. **Links:** every relative image or link target exists, and every file named in Appendix C.
2. **Figures:** 1-8 and A1 are captioned, each once; Figure 6 (unreleased spectra) is neither
   embedded nor linked, and no file of it is in the repository.
3. **Tables 1, 2, 4, 5 and the summary table:** every row is rebuilt from the CSVs and must
   appear in the note as it stands.
4. **Text:** each sentence fragment in :func:`fragments` is filled with the value from its
   table and must appear in the note.

``--uncovered`` lists the lines with numbers that nothing above touches, to be read by eye.
Exits non-zero if anything fails.  ``python -m hypernet.wiggles.note_check [--uncovered]``.
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

from hypernet.wiggles import DATA_DIR, REPO, WIGGLES_DIR

NOTE = os.path.join(REPO, 'reports', 'wiggles_technical_note.md')
NARROW = ('122302', '122304', '120242')
SAME = ('121222', '121231', '122303', '122305')
WATER = {'BEFR': ('Berre lagoon', 'dark'), 'THFR': ('Thau lagoon', 'dark'),
         'VEIT': ('Acqua Alta', 'clear'), 'GAIT': ('Lake Garda', 'clear'),
         'MAFR': ('Gironde', 'turbid')}


def csv(name, folder=WIGGLES_DIR):
    return pd.read_csv(os.path.join(folder, name + '.csv'))


def flat(text):
    """One line, without emphasis: what is compared."""
    return re.sub(r'\s+', ' ', re.sub(r'\*+', '', text))


def minus(x):
    return x.replace('-', '−')


def pc(x, d=0):
    """Percent of a fraction, '-0' as '0'."""
    v = round(100 * float(x), d) + 0.0
    return minus('%.*f' % (d, v))


def num(x, d=2):
    return minus('%.*f' % (d, round(float(x), d) + 0.0))


def row(*cells):
    return '| ' + ' | '.join(cells) + ' |'


def scores():
    r = csv('phase3_vs_prediction')
    r = r[r['half'] == 'test'].assign(i=lambda d: d['system_id'].str[-6:])
    return r.set_index(['i', 'method', 'line'])


def rows():
    """[(table, expected row)]"""
    out = []
    s = csv('l1a_split')
    s['site'] = s['site'].str[:4]
    s['i'] = s['row'].str.extract(r'(\d{6})')[0]
    for site, i in (('BEFR', '122302'), ('THFR', '122302'), ('VEIT', '122304'), ('VEIT', '122305'),
                    ('GAIT', '120242'), ('GAIT', '121222'), ('MAFR', '121231'), ('MAFR', '122303')):
        g = s[(s['site'] == site) & (s['i'] == i)]
        out.append(('Table 1', row('%s, %s' % (site, WATER[site][0]), WATER[site][1], i, str(len(g)),
                                   str((g['sky'] == 'clear').sum()), '%d / %d' % tuple(
                                       (g['split'] == k).sum() for k in ('cal', 'test')))))
    out.append(('Table 1', row('all', '', '', str(len(s)), str((s['sky'] == 'clear').sum()), '%d / %d' % tuple(
        (s['split'] == k).sum() for k in ('cal', 'test'))).replace('|  |', '| |').replace('|  |', '| |')))
    t = csv('srf_table', DATA_DIR)
    for (inst, cal), g in t.groupby(['instrument', 'cal_period']):
        e, ld = (g[g['channel'] == c].iloc[0] for c in ('E', 'Ld'))
        out.append(('Table 2', row(
            inst[-6:], cal[:7], str(e['n_sequences']), num(e['fwhm_gauss_550']), num(ld['fwhm_gauss_550']),
            '%s ± %s' % (num(e['delta_fwhm']), num(e['delta_fwhm_err'])), num(e['lab_dfwhm']),
            'Gaussian' if e['shape'] == 'gauss' else num(e['shape_p']),
            'corrected' if e['method'] == 'srf' else 'linear')))
    r, g3 = scores(), csv('phase3_g3_numbers').assign(i=lambda d: d['system_id'].str[-6:]).set_index('i')
    f = csv('final_metrics').query("run == 'holdout_ship' and part == 'test' and method == 'product'")
    f = f.assign(i=f['system_id'].str[-6:]).set_index('i')
    verdict = {'122302': 'pass', '122304': 'gain below minimum', '120242': 'too few'}
    for i in NARROW + SAME:
        a, b, c = r.loc[(i, 'srf', 'solar')], r.loc[(i, 'ruddick2023', 'solar')], r.loc[(i, 'srf', 'cahk')]
        if i in SAME:
            assert f.loc[i, 'reduction'] == 0
        away = num(g3.loc[i, 'away_ratio'])
        out.append(('Table 4', row(
            i, str(a['n']), '%s %% (%s to %s)' % (pc(a['measured']), pc(a['lo']), pc(a['hi'])),
            pc(f.loc[i, 'reduction']) + ' %' if i in NARROW else '0, linear', pc(b['measured']) + ' %',
            pc(c['measured']) + ' %', away + (' (%s)' % num(g3.loc[i, 'min_away']) if i in NARROW else ''),
            verdict.get(i, 'leave as is'))))
        if i in NARROW:
            out.append(('Summary', row(
                i, str(a['n']), '%s %% (%s-%s)' % (pc(a['measured']), pc(a['lo']), pc(a['hi'])),
                pc(a['predicted']) + ' %', pc(a['minimum']) + ' %',
                '%d of %d' % (round(a['improved'] * a['n_defined']), a['n_defined']))))
    u = budget()
    for nm, c in (('noise of the E scans', 'random'), ('width of the E response', 'srf_E'),
                  ('width of the L response', 'srf_L'), ('wavelength scale, E and L', 'scale'),
                  ('how the windows are weighted in the width fit', 'weights'),
                  ('exponent of the flat-topped E', 'shape_p'),
                  ('model: sun angle, water vapour, ozone', 'emod'),
                  ('model: solar fine structure it lacks', 'fine'), ('total', 'total'),
                  ('size of the correction', 'correction')):
        out.append(('Table 5', row(nm, *(num(u.loc[b, c]) for b in (
            'five solar lines', 'Ca H/K', 'away from lines, 400-680 nm')))))
    return out


def budget():
    return csv('note_uncertainty').query("system_id == 'all'").set_index('band')


def fragments():
    """Text of the note with its numbers taken from the tables."""
    r, u, nf = scores(), budget(), csv('note_figures').set_index(['figure', 'item'])['value']
    t = csv('srf_table', DATA_DIR).query("channel == 'E'").assign(i=lambda d: d['instrument'].str[-6:])
    nar, sam = t[t['i'].isin(NARROW)], t[t['i'].isin(SAME)]
    h2, h1 = (nf['fig3'][nf['fig3'].index.str.startswith('narrow-E ' + h)] for h in ('H2', 'H1'))
    g3 = csv('phase3_g3_numbers').set_index('system_id')
    rt = csv('phase3_g3_scale').query("half == 'test'").set_index('system_id')['rms_ratio']
    assert (rt > 1).all()                                  # "helps on none of the four"
    fl = csv('phase3_vs_prediction_floor').query("half == 'both'").set_index('system_id').loc['HYPSTAR_122304']
    com = csv('phase3_vs_prediction_common').set_index(['a', 'b']).loc[('HYPSTAR_122304', 'HYPSTAR_122305')]
    cor = csv('phase3_g3_corr').set_index(['system_id', 'method'])['corr_model']
    ft = csv('phase3_features').query("method == 'srf'")
    sh = csv('phase3_vs_prediction_shape').query("case == 'truth_gauss' and system_id == 'HYPSTAR_122304'")['solar']
    ap = csv('phase3_vs_prediction').query("half == 'test_apart' and method == 'srf' and line == 'solar'").set_index(
        'system_id')['measured']
    fin = csv('final_metrics_diff').query("part == 'test'").set_index('system_id')['final_table']
    v = csv('phase2_veit_check').set_index('method')
    d = csv('phase1_degradation').query("instrument == 'HYPSTAR_122304' and method == 'srf' and h == 1")
    d = d.set_index(['kind', 'value'])['reduction']
    ps = csv('phase2_shape_check').query("case == 'lab_E_supergauss' and method == 'srf' and variant != 'shaped'")['reduction']
    o2 = csv('final_o2').query("half == 'test'").set_index(['system_id', 'band'])['ratio']
    pw = csv('phase3_g3_pwv').query("half == 'test'").set_index('region')['improved']
    pa = csv('phase3_panthyr_ratios').query("system_id == 'HYPSTAR_122304' and method == 'srf' and h == 5 and width == 10")
    pa = pa.set_index('panthyr')
    wp = csv('wavescale_window_pattern', DATA_DIR)['pattern']
    va = csv('l1a_window_pattern_variants').query("variant == 'telluric'").set_index('channel')['var_removed']
    bl = csv('phase0_budget_rho2').query("by == 'cls' and name == 'narrow-E'").set_index('group')['left_H12']
    lag = csv('phase0_stability')
    lim = ft[[c for c in ft if re.match(r's\d+_abs_change', c)]].max().max()
    s = lambda i: r.loc[(i, 'srf', 'solar')]
    rk = [-100 * r.loc[(i, 'ruddick2023', 'solar')]['measured'] for i in NARROW]
    assert lag['max_std'].max() < 0.2 and (wp.abs().max() < 0.225)
    assert ft['height_abs_change'].max() < 0.3 and lim < 0.225
    assert max(sam['delta_fwhm'].abs().max(), sam['lab_dfwhm'].abs().max()) < 0.09
    assert s('122304')['measured'] < s('122304')['minimum'] and s('122302')['measured'] > s('122302')['minimum']
    i4 = 'HYPSTAR_122304'
    return [
        'its response function is %s to %s nm narrower' % (num(nar['delta_fwhm'].min()), num(nar['delta_fwhm'].max())),
        'predicts %.0f to %.0f %% of the wiggle measured' % (h2.min(), h2.max()),
        'predicts %.0f to %.0f %% (Figure 3)' % (h1.min(), h1.max()),
        'is %s %% for this instrument; it reached %s %%' % (pc(s('122304')['minimum']), pc(s('122304')['measured'])),
        'to about %s %% (§6.5)' % pc(fl['reachable']),
        'the line excess grows by %.0f to %.0f %%' % (min(rk), max(rk)),
        'irradiance by %s %% (rms), with an uncertainty of %s %%' % (num(u.loc['five solar lines', 'correction']),
                                                                    num(u.loc['five solar lines', 'total'])),
        'With linear interpolation (grey) it reaches %.1f %%' % nf[('fig1', 'max_error_linear')],
        'leaves %s %% of the rms at Ca H/K and %s %% at the G band' % (pc(bl['CaHK']), pc(bl['G'])),
        'about %s %% of its gain if the wavelength scale is wrong by 0.05 nm' % pc(d[('shift', 0.05)]),
        '%s to %s %% if the width of E' % tuple(sorted(pc(d[('dfwhm_E', k)]) for k in (-0.1, 0.1))),
        '%s to %s %% for L' % tuple(sorted(pc(d[('dfwhm_L', k)]) for k in (-0.1, 0.1))),
        'assumes a Gaussian, %s to %s %% of the gain remains' % (pc(ps.min()), pc(ps.max())),
        'misses the minimum by %.0f points, %s %% against %s %%, and the prediction by %.0f points' % (
            100 * (s('122304')['minimum'] - s('122304')['measured']), pc(s('122304')['measured']),
            pc(s('122304')['minimum']), 100 * (s('122304')['predicted'] - s('122304')['measured'])),
        'median line excess by %s %%, against' % pc(g3.loc['HYPSTAR_121231', 'excess_ratio'] - 1),
        'near the lines changes by %s %%' % pc(rt['HYPSTAR_121231'] - 1, 1),
        'the scores are %s, %s and %s %% on the same' % tuple(pc(fin['HYPSTAR_' + i]) for i in NARROW),
        'reduction is %s %% on 122302 and %s %% on 122304' % (pc(ap['HYPSTAR_122302']), pc(ap[i4])),
        'and in no table, gives %s %%' % pc(v.loc['srf', 'red_solar']),
        'change of the peak is at most %.2f %%' % ft['height_abs_change'].max(),
        'between 600 and 830 nm change by at most %.2f %%' % lim,
        'goes from %s to %s on 122302 and from %s to %s on 122304' % tuple(num(cor[(i, m)]) for i in (
            'HYPSTAR_122302', i4) for m in ('linear', 'srf')),
        'largest possible reduction is %s %% (%s to %s), not the %s %%' % (
            pc(fl['reachable']), pc(fl['reachable_lo']), pc(fl['reachable_hi']), pc(s('122304')['predicted'])),
        'correlates at %s between the two instruments before the correction and at %s after' % (
            num(com['linear']), num(com['srf'])),
        'ends %s times above its neighbour' % num(fl['srf_over_partner']),
        'would give %s to %s %%' % (pc(sh.min()), pc(sh.max())),
        'for the %d clear sequences of the three' % u['n'].iloc[0],
        'leave out is %.1f %% of Ed (rms over the two bands) and %.2f %% in the water bands' % (
            u.loc['O2 bands (linear)', 'not_applied'], u.loc['water bands (linear)', 'not_applied']),
        'with %s %% against %s %%. Structure' % (pc(s('122304')['measured']), pc(s('122304')['minimum'])),
        'the gain there to about %s %%' % pc(fl['reachable']),
        '%s nm rms, up to %s nm' % (num(np.sqrt(np.mean(wp ** 2))), num(wp.abs().max())),
        '720 and 820 nm in %s and %s %%' % (pc(pw['W720']), pc(pw['W820'])),
        'to %s in O₂-A and %s in O₂-B on 122302 (linear = 1), but leaves it at %s in both' % (
            num(o2[('HYPSTAR_122302', 'O2A')]), num(o2[('HYPSTAR_122302', 'O2B')]), num(o2[(i4, 'O2A')])),
        'differences %s, %d matches)' % (num(pa.loc['8697/8699', 'diff_solar']), pa.loc['8697/8699', 'n']),
        '(%s, %d matches)' % (num(pa.loc['8533/8534', 'diff_solar']), pa.loc['8533/8534', 'n']),
        'explain a third of its variance in E and about half in L' if
        abs(va['E'] - 1 / 3) < 0.03 and abs(va['Ld'] - 0.5) < 0.05 else 'VARIANCE SHARES CHANGED',
        'in both on 122304' if abs(o2[(i4, 'O2A')] - o2[(i4, 'O2B')]) < 0.01 else 'O2 RATIOS DIFFER',
    ]


def links(text):
    base, bad = os.path.dirname(NOTE), []
    for m in re.finditer(r'!?\[[^\]]*\]\(([^)\s]+)\)', text):
        if not re.match(r'[a-z]+://|#', m.group(1)) and not os.path.exists(os.path.join(base, m.group(1))):
            bad.append(m.group(1))
    app = text[text.index('## Appendix C'):text.index('## References')]
    folder = None
    for f in re.findall(r'`([^`]+\.(?:py|csv))`', app):
        folder = os.path.dirname(f) or folder
        if not os.path.exists(os.path.join(REPO, folder, os.path.basename(f))):
            bad.append(f)
    for m in re.findall(r'python -m (hypernet[.\w]+)', app):
        if not os.path.exists(os.path.join(REPO, m.replace('.', '/') + '.py')):
            bad.append(m)
    return bad


def figures(text):
    """Problems with the figures, as a list of messages."""
    bad = []
    caps = re.findall(r'^\*Figure (A?\d+)(?:\.| is supplied)', text, re.M)
    if caps != ['1', '2', '3', '4', '5', '6', '7', '8', 'A1']:
        bad.append('captions %s' % caps)
    if re.findall(r'!\[Figure (A?\d+)\]', text) != [c for c in caps if c != '6']:
        bad.append('embedded figures')
    if re.search(r'\]\([^)]*(fig6|figs_spectra|before_after)', text):
        bad.append('Figure 6 is linked')
    folder = os.path.join(REPO, 'reports', 'figs', 'note')
    bad += ['Figure 6 in the repository: ' + f for f in os.listdir(folder) if 'fig6' in f]
    return bad


def check():
    """[(what, problem)] of everything that fails, and how much was checked."""
    text = open(NOTE).read()
    f, fails = flat(text), []
    r, g = rows(), fragments()
    fails += [(t, x) for t, x in r if flat(x) not in f]
    fails += [('text', x) for x in g if flat(x) not in f]
    fails += [('link', x) for x in links(text)] + [('figure', x) for x in figures(text)]
    return fails, (len(r), len(g))


def uncovered():
    f = flat(open(NOTE).read().split('## References')[0])
    for x in [x for _, x in rows()] + fragments():
        f = f.replace(flat(x), ' [..] ')
    for s in re.split(r'(?<=[.:]) (?=[A-Z|#\-])| - ', f):
        t = re.sub(r'\b1[12]\d{4}\b|Figures?\s\w+|Tables?\s\w+|§[\d.]+|\(?20[12]\d\)?|\[\.\.\]', '', s)
        if re.search(r'\d', t):
            print('-', s.strip()[:300])


def main(argv=None):
    ap = argparse.ArgumentParser(description='numbers and links of the technical note')
    ap.add_argument('--uncovered', action='store_true')
    a = ap.parse_args(argv)
    fails, n = check()
    for w, x in fails:
        print('FAIL %-8s %s' % (w, x))
    print('%d table rows, %d text fragments, links and figures: %s' % (*n, '%d FAIL' % len(fails) if fails else
                                                                      'all agree'))
    if a.uncovered:
        uncovered()
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
