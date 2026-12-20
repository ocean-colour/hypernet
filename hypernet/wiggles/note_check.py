"""Check ``reports/wiggles_technical_note.md`` against the committed tables (L1A prompts, 20b).

1. **Links:** every relative image or link target exists, in this note and in the frozen draft of
   2026-12-16, and every file named in Appendix C.
2. **Figures:** 1-9 and A1 are captioned, each once; Figure 6 (unreleased spectra) is neither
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
FROZEN = os.path.join(REPO, 'reports', 'wiggles_technical_note_2026-12-16.md')   # the draft Kevin reviewed
NARROW = ('122302', '122304', '120242')
SAME = ('121222', '121231', '122303', '122305')
PIX = 0.49            # nm, pixel spacing of all seven instruments (§6.1)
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
    out += sun_atmosphere()[0] + metric_sensitivity()[0] + pattern_reference()[0]
    return out


def budget():
    return csv('note_uncertainty').query("system_id == 'all'").set_index('band')


#: Table 6 (§3.1): row label -> region in ``note2_sun_atmosphere.csv``.
SA_REGIONS = {'the five scored lines': 'five lines', 'Ca H/K': 'Ca H/K', 'O₂-B, 684-700 nm': 'O2 B',
              'O₂-A, 755-775 nm': 'O2 A', 'water, 700-745 nm': 'H2O 720', 'water, 785-845 nm': 'H2O 820',
              'water, 925-965 nm': 'H2O 940', 'away from the lines': 'away from lines',
              '400-900 nm, all': '400-900 nm, all'}
SA_BANDS = ('O2 B', 'O2 A', 'H2O 720', 'H2O 820', 'H2O 940')


def metric_sensitivity():
    """Appendix D (tech-note edits, prompt 3): table rows and text fragments."""
    s = csv('note2_metric_sensitivity_summary')
    v = csv('note2_metric_sensitivity')
    out = []
    for r in s.to_dict('records'):
        nh = r['no_harm_fails'] if isinstance(r['no_harm_fails'], str) else '—'
        if isinstance(r['no_harm_undefined'], str) or not pd.isna(r['no_harm_undefined']):
            nh += ' (%s: undefined)' % str(r['no_harm_undefined']).split('.')[0]
        cells = ['%g nm' % r['h'], '± %g nm' % r['half'],
                 '%s %% (%s)' % (pc(r['red_srf_122302']), pc(r['min_122302'])),
                 '%s %% (%s)' % (pc(r['red_srf_122304']), pc(r['min_122304'])) +
                 ('' if r['gain_122304'] else ', short'),
                 pc(r['red_srf_120242']) + ' %',
                 '%s to %s %%' % (pc(r['red_ruddick_narrow_min']), pc(r['red_ruddick_narrow_max'])),
                 '%s to %s %%' % (pc(r['red_srf_alike_min']), pc(r['red_srf_alike_max'])),
                 '%s / %s' % (num(r['narrow_min_line_over_away']), num(r['alike_max_line_over_away'])), nh]
        if (r['h'], r['half']) == (1.0, 5.0):
            cells = ['**%s**' % c for c in cells]
        out.append(('Table D1', row(*cells)))
    assert s['ranking_narrow_as_g3'].all() and s['groups_apart'].all() and s['gain_122302'].all()
    assert s['most_narrow'].all() and s['away_all'].all()
    short = s[~s['gain_122304']]
    assert set(short['h']) <= {0.5, 1.0} and s[s['h'] == 2.0]['gain_122304'].all()
    edge = s[(s['h'] < 2) & s['gain_122304']]                          # the one marginal pass
    assert len(edge) == 1
    e = edge.iloc[0]
    fails = s['no_harm_fails'].fillna('')
    sm = s[s['h'] < 2]
    big = s[s['h'] == 2]
    frag = [
        'falls short in %d of the 6 combinations with a step of 0.5 or 1 nm' % len(short),
        'at (%g nm, ± %g nm) it meets its minimum to within %.1f points' % (
            e['h'], e['half'], 100 * (e['red_srf_122304'] - e['min_122304'])),
        'all three windows: %s to %s %% against minima of %s to %s %%' % (
            pc(big['red_srf_122304'].min()), pc(big['red_srf_122304'].max()),
            pc(big['min_122304'].min()), pc(big['min_122304'].max())),
        'between %s and %s %% at steps of 0.5 and 1 nm' % (
            pc(sm['red_srf_alike_min'].min()), pc(sm['red_srf_alike_max'].max())),
        'from %s to %s %% at 2 nm' % (pc(big['red_srf_alike_min'].min()), pc(big['red_srf_alike_max'].max())),
        'fails its no-harm test on at least one instrument in %d of the 9, and on 121231 in %d' % (
            (fails != '').sum(), fails.str.contains('121231').sum()),
        'never lowers the line excess: from %s to %s %%' % (
            pc(s['red_ruddick_narrow_min'].min()), pc(s['red_ruddick_narrow_max'].max())),
        'with a step of 0.5 nm (%s to %s against %s to %s at 1 nm,' % (
            num(s[s['h'] == 0.5]['narrow_min_line_over_away'].min()),
            num(s[s['h'] == 0.5]['narrow_min_line_over_away'].max()),
            num(s[s['h'] == 1.0]['narrow_min_line_over_away'].min()),
            num(s[s['h'] == 1.0]['narrow_min_line_over_away'].max())),
    ]
    assert int((v['n'].groupby([v['h'], v['half']]).sum() == 111).all())
    from hypernet import twin
    sp = {round(float(np.median(np.diff(x[(x > 400) & (x < 700)]))), 2)
          for k, x in twin.load_grids().items() if k.startswith('grid_L')}
    assert len(sp) == 1
    frag.append('which is %.2f nm on all seven instruments' % sp.pop())
    return out, frag


def _detrended(s):
    from hypernet.wiggles.l1a_window_pattern import detrend
    s = s.dropna()
    return pd.Series(detrend(s.index.values, s.values)[0], s.index)


def pattern_reference():
    """Appendix A (tech-note edits, prompt 4): Table A1 rows and the text fragments."""
    from hypernet.wiggles.l1a_window_pattern import lag_summary
    rms = lambda v: float(np.sqrt(np.mean(np.asarray(v, float) ** 2)))  # noqa: E731
    sm = csv('note2_pattern_reference_summary').query("channels == 'E+Ld'").set_index(
        ['variant', 'windows'])
    w = csv('note2_pattern_reference').set_index('lam_center')
    win = w['hsrs_E+Ld'].dropna().index
    h, i = _detrended(w['hsrs_E+Ld']), _detrended(w['iag_E+Ld'])
    shared = {k: np.sqrt(np.mean(h[ww] * i[ww])) for k, ww in (
        ('all', win), ('clean', w.index[w['clean'].astype(bool)]))}
    frac = shared['all'] ** 2 / np.mean(h ** 2)
    assert 0.4 < frac < 0.6 and sm.loc[('iag', 'all'), 'rms_common'] < sm.loc[('hsrs', 'all'), 'rms_common']
    va = csv('l1a_window_pattern_variants').set_index(['variant', 'channel'])['var_removed']
    lab = csv('lab_window_pattern_summary').query("instrument == 'common'").iloc[0]
    assert abs(lab['frac_removed_v2'] - 0.2) < 0.03
    ll = csv('note2_lamp_lines')
    kr = ll[ll['kr']].set_index('reference')
    rank = {v: int((g['D'] >= kr.loc[v, 'D']).sum()) for v, g in ll.groupby('reference')}
    assert all(1 < r < 20 for r in rank.values()) and (kr['D_lab'] < 0.01).all()
    lg = lag_summary(csv('l1a_window_pattern_lags')).query("variant == 'hsrs'")['slope']
    sp = csv('phase2_shape_pattern').query("case != 'gauss'").groupby(['case', 'channel'])['resid'].agg(rms)
    wp = csv('wavescale_window_pattern', DATA_DIR).set_index('lam_center')['pattern']
    # each instrument (E and Ld averaged) against the median of all, HSRS, 27 windows
    g = csv('l1a_window_pattern_groups').set_index('lam_center')
    g = g[[c for c in g if not c.endswith(' Lu')]]
    q = g.T.groupby(g.columns.str.split(' ').str[0]).mean().T.apply(_detrended)
    cc = q.corrwith(q.median(axis=1))
    out = [('Table A1', row(*c)) for c in (
        ['solar reference (HSRS)', 'it changes with the reference, and vanishes with the right one',
         'refit against the IAG solar atlas (Reiners et al. 2016), measured with another instrument',
         'it changes by %s nm rms, as the two spectra predict, but does not shrink: %s nm against '
         '%s; about half its variance is common to both' % (
             num(sm.loc[('iag', 'all'), 'rms_diff_hsrs']), num(sm.loc[('iag', 'all'), 'rms_common']),
             num(sm.loc[('hsrs', 'all'), 'rms_common']))],
        ['water vapour and other absorbers', 'it follows the slant column',
         'absorption by water, O₂ and O₃ in the reference; O₂-O₂; regression on the water column',
         'water vapour lines explain a third of its variance in E and about half in L; O₂-O₂ moves '
         'the windows by %s nm' % num(rms(w['o4_shift']), 3)],
        ['lab wavelength calibration', 'each instrument shows its own lamp-line residual',
         'residuals of the lab polynomial at the lamp lines',
         'about %d %% of its variance (correlation %s)' % (round(100 * lab['frac_removed_v2'], -1),
                                                         num(lab['corr_v2']))],
        ['lab calibration: the set of lamp lines',
         'the two instruments calibrated with 19 lines (with Kr) differ from the five with 13',
         'the two against the other five, and every other pair likewise',
         'they differ by %s nm (HSRS) and %s nm (IAG), %s and %s of the 21 pairs: no more than '
         'chance' % (num(kr.loc['hsrs', 'D']), num(kr.loc['iag', 'D']),
                     ORD[rank['hsrs']], ORD[rank['iag']])],
        ['processor', 'it is absent before resampling, and moves with the pixels',
         'refit on native (L1A) spectra; lag between instruments whose pixels differ by up to %.0f nm'
         % lag_summary(csv('l1a_window_pattern_lags')).query("variant == 'hsrs'")['offset_range'].max(),
         'present on L1A; fixed in wavelength: lag slope %s and %s (1 if fixed in pixel)' % tuple(
             num(x) for x in lg)],
        ['the fit itself', 'it changes with the shape of the response function, or with the baseline',
         'pseudo-Voigt, super-Gaussian and asymmetric response functions in simulation; a quadratic baseline',
         'the shapes make at most %s nm; a quadratic baseline removes %s %% of its variance in E and '
         '%s %% in L' % (num(sp.max()), pc(va[('quad', 'E')]), pc(va[('quad', 'Ld')]))],
    )]
    frag = [
        'correlates with the median of all at %s to %s' % (num(cc.min()), num(cc.max())),
        'use the %d windows from %d nm' % (len(win), win.min() - 5),
        'where the pattern is %s nm rms against HSRS' % num(sm.loc[('hsrs', 'all'), 'rms_common']),
        'disagree by %s nm rms in these windows' % num(rms(w.loc[win, 'ref_only'])),
        '410-420 nm (%s nm), sits on the Hδ line, where they disagree by %s nm' % (
            num(wp.loc[415.0]), num(w.loc[415.0, 'ref_only'])),
        'About %s nm rms is common to both references (%s nm in the %d windows free of telluric '
        'lines)' % (num(shared['all']), num(shared['clean']), int(w['clean'].sum())),
    ]
    assert abs(wp.loc[415.0]) > 0.95 * wp.abs().max()                  # "one of the two largest"
    return out, frag


ORD = {1: 'first', 2: 'second', 3: 'third', 4: 'fourth', 5: 'fifth', 6: 'sixth', 7: 'seventh',
       8: 'eighth', 9: 'ninth', 10: 'tenth', 11: '11th', 12: '12th', 13: '13th', 14: '14th',
       15: '15th', 16: '16th', 17: '17th', 18: '18th', 19: '19th', 20: '20th'}


def figure_numbers():
    """Figures 1 and 9 (tech-note edits, prompt 6): text fragments from ``note_figures.csv``."""
    nf = csv('note_figures').set_index(['figure', 'item'])['value']
    f9 = nf['fig9']
    p = lambda sn, ch: f9[f9.index.str.startswith('%s %s' % (sn, ch)) & f9.index.str.endswith(' p')]  # noqa: E731
    fl = f9[f9.index.str.endswith('floor')]
    hg, ar = fl[~fl.index.str.contains('763.5')], fl[fl.index.str.contains('763.5')]
    ped = f9[f9.index.str.endswith('pedestal')]
    others = pd.concat([p('122304', 'L'), p('122305', 'E'), p('122305', 'L')])
    assert p('122304', 'E').min() > others.max()                 # "flat-topped ... against"
    assert (ped > 0).any() and (ped < 0).any()                   # "in either direction"
    return [
        'their central wavelengths differ by %s nm, their\nwidths by %s nm' % (
            num(nf[('fig1', 'dcw_L_minus_E')]), num(nf[('fig1', 'dfwhm_L_minus_E')])),
        'exponent %.1f to %.1f fits it, against %.1f to\n%.1f for its L channel' % (
            p('122304', 'E').min(), p('122304', 'E').max(), others.min(), others.max()),
        'down to %.1f to %.1f %% of the peak, the argon line only to\n%.0f to %.0f %%' % (
            100 * hg.min(), 100 * hg.max(), 100 * ar.min(), 100 * ar.max()),
        'by up to %.1f %% of the peak, in either direction' % (100 * ped.abs().max()),
    ]


def raman():
    """§6.5 (tech-note edits, prompt 5): Raman scattering in the water, text fragments."""
    t = csv('note2_raman').set_index('system_id')
    mafr = t[t['site_code'] == 'MAFR']
    assert (mafr['rf547'] < 1e-3).all() and (mafr['corr'] > 0).all()   # "negligible", "even"
    assert (t['ratio'] < 0.05).all()                                    # "far too weak"
    return [
        'On 122304 it makes a line excess %s %% of what is left, on 122305 %s %%, and at most '
        '%s %% on any instrument' % (pc(t.loc['HYPSTAR_122304', 'ratio'], 1),
                                    pc(t.loc['HYPSTAR_122305', 'ratio'], 1), pc(t['ratio'].max(), 1)),
        'correlates with it (%s to %s)' % (num(t['corr'].min()), num(t['corr'].max())),
        'It accounts for\nat most %.0f %% of the line excess left' % (100 * t['ratio'].max()),
        'Raman scattering makes at most %s %% of it (§6.5)' % pc(
            t.loc[['HYPSTAR_122304', 'HYPSTAR_122305'], 'ratio'].max(), 1),
    ]


def open_questions():
    """§9.2 (tech-note edits, prompt 8): the floor at VEIT against GAIT, text fragments."""
    com = csv('phase3_vs_prediction_common').set_index(['a', 'b'])['srf']
    fl = csv('phase3_vs_prediction_floor').query("half == 'both'").set_index('system_id')['n']
    return [
        'What is left correlates at %s between 122304 and 122305 after the correction' % num(
            com[('HYPSTAR_122304', 'HYPSTAR_122305')]),
        'the\n  correlation is %s, so the floor' % num(com[('HYPSTAR_120242', 'HYPSTAR_121222')]),
        'but 120242 has only %d\n  sequences' % fl['HYPSTAR_120242'],
    ]


def sun_atmosphere():
    """§3.1 (tech-note edits, prompt 2): Table 6 rows and the text fragments."""
    t = csv('note2_sun_atmosphere')
    v = t.set_index(['cls', 'case', 'region'])['ratio']
    w = t.query("case == 'full model'").set_index(['cls', 'region'])['rms']
    sun, atm = 'sun alone, smooth 10 nm', 'atmosphere alone, smooth 10 nm'
    out = []
    for lab, reg in SA_REGIONS.items():
        cells = [lab]
        for cls in ('narrow E', 'E ~ L'):
            x = 1e3 * w[(cls, reg)]
            cells += ['%.*f' % (2 if x < 1 else 1, x), pc(v[(cls, sun, reg)]) + ' %', pc(v[(cls, atm, reg)]) + ' %']
        out.append(('Table 6', row(*cells)))
    sp = t[t['study'] == 'split'].pivot_table(index=['cls', 'region'], columns='case', values='ratio')
    d = max((sp['%s, smooth 10 nm' % p] - sp['%s, smooth 20 nm' % p]).abs().max() for p in ('sun alone', 'atmosphere alone'))
    n = t[t['cls'] == 'narrow E'].set_index(['case', 'region'])['ratio']
    cases = lambda study, cls='narrow E': t[(t['study'] == study) & (t['cls'] == cls)]['case'].unique()  # noqa: E731
    md, z = cases('diffuse airmass'), cases('sza')
    z60 = [c for c in z if 'SZA 75' not in c]
    band = lambda cs: [n[(c, b)] for c in cs for b in SA_BANDS]  # noqa: E731
    assert min(band(['SZA 75 (ref 45)'])) >= 0.5                       # "by half or more at 75°"
    for cls in ('narrow E', 'E ~ L'):                                    # "at most a tenth"
        assert max(v[(cls, atm, r)] for r in ('five lines', 'away from lines')) <= 0.1
    no2 = lambda c, cls, reg='five lines': v[(cls, [k for k in cases('no2', cls) if c in k][0], reg)]  # noqa: E731
    o4 = lambda cls, reg='five lines': v[(cls, cases('o4', cls)[0], reg)]  # noqa: E731
    ed = 'Ed change 400-700 nm (%)'
    frag = [
        '20 nm changes no share by more than %d points' % np.ceil(100 * d),
        '0.5 % with the diffuse air mass' if max(n[(c, 'five lines')] for c in md) <= 0.005 else 'DIFFUSE CHANGED',
        'by at most %.1f %% for zenith angles of 20 to 60°, and by %.1f %% at 75°' % (
            100 * max(n[(c, 'five lines')] for c in z60), 100 * n[('SZA 75 (ref 45)', 'five lines')]),
        'changes by up to %.0f %% with the diffuse air mass, by %.0f to %.0f %%' % (
            100 * max(band(md)), 100 * min(band(z60)), 100 * max(band(z60))),
        'changes the shape of Ed by %.1f %% between 400 and 700 nm' % no2('polluted', 'narrow E', ed),
        'by only %.1f %% on 122304 and %.1f %% on 122305, and the clean column by %.1f %% or less' % (
            100 * no2('polluted', 'narrow E'), 100 * no2('polluted', 'E ~ L'),
            100 * max(no2('clean', c) for c in ('narrow E', 'E ~ L'))),
        'it changes the shape of Ed by %.1f %%' % o4('narrow E', ed),
        'the predicted wiggle at the lines by %.1f %%' % (100 * max(o4(c) for c in ('narrow E', 'E ~ L'))),
    ]
    return out, frag


def fragments():
    """Text of the note with its numbers taken from the tables."""
    r, u, nf = scores(), budget(), csv('note_figures').set_index(['figure', 'item'])['value']
    t = csv('srf_table', DATA_DIR).query("channel == 'E'").assign(i=lambda d: d['instrument'].str[-6:])
    nar, sam = t[t['i'].isin(NARROW)], t[t['i'].isin(SAME)]
    fw = csv('srf_table', DATA_DIR)['fwhm_gauss_550']                # §1: pixels per FWHM (Chance et al. 2005)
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
    return sun_atmosphere()[1] + metric_sensitivity()[1] + pattern_reference()[1] + raman() + open_questions() + figure_numbers() + [
        'its SRF is %s to %s nm narrower' % (num(nar['delta_fwhm'].min()), num(nar['delta_fwhm'].max())),
        'A HYPSTAR has %.0f\nto %.0f pixels per FWHM' % (fw.min() / PIX, fw.max() / PIX),
        'predicts %.0f to %.0f %% of the wiggle measured' % (h2.min(), h2.max()),
        'predicts %.0f to %.0f %% (Figure 3)' % (h1.min(), h1.max()),
        'is %s %% for this instrument; it reached %s %%' % (pc(s('122304')['minimum']), pc(s('122304')['measured'])),
        'to about %s %% (§6.5)' % pc(fl['reachable']),
        'makes the line excess grow by %.0f to %.0f %%' % (min(rk), max(rk)),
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
        'change of its\nheight is at most %.2f %%' % ft['height_abs_change'].max(),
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


def targets(text):
    """Relative link and image targets of a note in ``reports/`` that do not exist."""
    base, bad = os.path.dirname(NOTE), []
    for m in re.finditer(r'!?\[[^\]]*\]\(([^)\s]+)\)', text):
        if not re.match(r'[a-z]+://|#', m.group(1)) and not os.path.exists(os.path.join(base, m.group(1))):
            bad.append(m.group(1))
    return bad


def links(text):
    bad = targets(text)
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
    if caps != ['1', '2', '9', '3', '4', '5', '6', '7', '8', 'A1']:     # 9 sits beside 2 (§3)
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
    fails += [('frozen', x) for x in targets(open(FROZEN).read())]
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
