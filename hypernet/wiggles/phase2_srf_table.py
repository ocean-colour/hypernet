"""Phase 2, task 6: the per-instrument SRF table from Release 2 L2.

It was ``hypernet/data/srf_table.csv`` until L1A prompts task 19 and is now
``srf_table_pre_l1a.csv``.  The table in use comes from ``hypernet.wiggles.final_table``.

Sources (until the L1A delivery is fitted, every row is ``provisional``):

- ``release2_l2b``: ``hypernet/data/release2_srf_models.json``, the clear-sky
  median template fits of the 224 Release 2 L2B sequences, per instrument x
  IRR calibration (Phase 1 task 7).  E comes from L2 irradiance (resampled
  onto the L grid), fitted through each instrument's own E grid
  (``labcal.grid_for``; lab data prompts task 3).
- ``veit_l1a``: ``hypernet/data/veit_srf_model.json``, the L1A template fit of
  Kevin's VEIT sequence (122304, IRR 2024-11-12 / RAD 2024-11-08), preferred
  over the Release 2 row of that period.

**SRF shape** (lab data prompts task 3; Setup Q6-Q8).  ``shape``, ``shape_p``,
``shape_source``: E is ``supergauss`` on the instruments whose lab E lines
prefer it (``labcal.srf_shape_for``: chi2_sg < 0.5 chi2_g on the processor
epoch), with p the lab median at the period's lab epoch; every other row is
``gauss``.  A super-Gaussian row's FWHM(lambda) is the fit *with that shape*
(p fixed at the lab value): the ``E_sg`` models of ``release2_srf_models.json``
and ``veit_srf_model_lab_shape.json`` (``hypernet.wiggles.lab_shape_fits``).
``shape_p_field`` is the free-p field fit's median (a diagnostic) and
``fwhm_gauss_550`` the Gaussian template FWHM at 550 nm for comparison.
``srftable.model_from_row`` / ``srf_for`` return the shaped SRFModel, so
``edinterp.interpolate_ed_to_l`` convolves with it.

**Gate G1 on a shaped row.**  ``delta_fwhm`` (and so ``method``) uses the
*Gaussian-equivalent* E width, the Gaussian template fit (``fwhm_gauss_550``):
G1's 0.15 nm threshold was set with Gaussian SRFs, and the lab's own FWHMs
behave like Gaussian-fit widths too.  The FWHM of a flat-topped SRF is
0.25-0.30 nm larger than its Gaussian-equivalent width, so a Delta FWHM from
it (``delta_fwhm_shaped``, a diagnostic) is not comparable with the
threshold: it would flip 122304 @ 2024-11 to ``linear``.

**Lab validation.**  ``lab_epoch`` (``labcal.physical_epoch`` at the
channel's calibration date) and ``lab_minus_table_{405,436,546}``: the lab
width of that channel minus the row's FWHM(lambda) at Hg 404.66 (a blend),
435.83 and 546.07 nm (``hypernet/data/lab_srf.csv``), like with like
(``lab_fwhm_def``): for a Gaussian row the lab's FWHM (``lab``), for a
super-Gaussian row our super-Gaussian refit of the lamp line (``lab_sg_refit``,
``fwhm_sg``), since the lab's FWHM reads 0.1-0.15 nm below that on the
flat-topped E lines.  ``method_lab`` is gate
G1's rule on the lab Delta FWHM; where it disagrees with ``method`` the row is
reported, and for 122303 (lab data prompts task 3) the lab method is used with
a note.

Per row:

- the FWHM(lambda) quadratic, its covariance, the centroid offset and error;
- ``valid_from``: the channel's own calibration date (IRR for E, RAD for Ld);
- ``delta_fwhm`` = median FWHM_Ld - FWHM_E over 400-680 nm
  (``edinterp.delta_fwhm``) and ``method`` = gate G1's rule (>= 0.15 nm:
  srf);
- for L2-derived pairs, ``delta_fwhm_l1a_est``: delta_fwhm corrected by the
  L2-vs-L1A width bias measured on VEIT (``phase0c_validation.csv``, the "E
  via E grid" route), and ``method_l1a_est``.  ``method_sensitive`` marks rows
  where the two methods differ.  The lamp does not support that bias: against
  the lab FWHMs, L2 E (own grid) is no wider than Ld once the lab's FWHM
  definition is allowed for (``hypernet/wiggles/lab_l2_bias.py``,
  ``lab_l2_bias.csv``); the column is kept as the one-sequence L1A estimate;
- the wavelength-scale correction: the calibration-period median shift and
  stretch (common window pattern removed) of
  ``$OS_COLOR/hypernet/wiggles/phase2/wavescale_per_sequence.parquet`` (task
  4b), with errors 1.2533 sd / sqrt(n); the VEIT rows use its one sequence.

Run from the repository root: ``python -m hypernet.wiggles.phase2_srf_table``.

**The table from L1A** (``--l1a``; L1A prompts task 10) is written to
``hypernet/data/srf_table_cal.csv``.  ``source`` is
``phase0b_l1a``, still ``provisional``: it uses the clear sequences of the ``cal`` half only.
Differences from the above:

- widths: the median over the sequences in each 10 nm window of task 3's fits
  (``template_fits.parquet``, the windows behind ``srf_models.parquet``), then the quadratic
  with **equal window weights** and the covariance scaled by the residuals (JXP, Q&A Task 3).
  The windows stop at 865 nm: beyond, FWHM(lambda) is an extrapolation;
- E's shape is task 8's: the lab p on 120242 and 122302, p = 2.46 from the field
  (``shape_source = field``) for 122304 in both periods, Gaussian elsewhere;
- ``delta_fwhm_err``: bootstrap over the sequences (E and Ld drawn together).  It does not
  contain what all sequences share;
- scales from ``phase2_wavescale --l1a``, clear sequences; ``scale_shift_err`` as above;
- no ``delta_fwhm_l1a_est``, ``method_l1a_est`` or ``method_sensitive``.

``hypernet/wiggles/l1a_srf_table_compare.csv`` sets each row against the rows of
``srf_table_pre_l1a.csv`` for the same period (``l2_source``), the lab, the old window weights
(``*_mad``: 1.25 MAD / sqrt(n)) and the median of ``srf_models.parquet`` (``fwhm_550_seq``).
``gauss`` columns are Gaussian(-equivalent) widths, comparable whatever the shape p.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd

from hypernet import edinterp, labcal, srf
from hypernet.wiggles import DATA_DIR, OUT, TABLE_L2, WIGGLES_DIR

ROOT = os.path.join(os.getenv('OS_COLOR', '.'), 'hypernet', 'wiggles', 'phase2')
VEIT_CAL = '2024-11-08/2024-11-12'
LAMS = (400.0, 550.0, 700.0)
LAB_LINES = {'405': 404.6563, '436': 435.8328, '546': 546.0735}
#: Instruments whose method is taken from the lab if the data disagree
#: (lab data prompts task 3).
LAB_METHOD = ('HYPSTAR_122303',)


def l2_bias():
    """Median over 400-680 nm of (L2 - L1A) width bias, Ld minus E: the amount
    by which an L2-derived delta_fwhm is low (one VEIT sequence)."""
    v = pd.read_csv(os.path.join(WIGGLES_DIR, 'phase0c_validation.csv'))
    v = v[v['route'] == 'L2 route, E via E grid']
    lam = np.arange(400.0, 681.0, 1.0)
    d = {ch: np.interp(lam, g['lam'], g['diff']) for ch, g in v.groupby('channel')}
    return float(np.median(d['E'] - d['Ld']))


def _row(m, source, cal_period, provisional, e_grid, n_seq, note='', gauss=None, shape=None):
    """One row.  ``shape``: (p, source) if E's exponent is not the lab's (task 8)."""
    rad, irr = cal_period.split('/')
    cov = np.asarray(m.cov, float)
    sh = labcal.srf_shape_for(m.instrument, m.channel, irr if m.channel == 'E' else rad)
    if shape is not None:
        sh = dict(sh, shape='supergauss', shape_p=shape[0], shape_source=shape[1])
    if sh['shape'] != m.shape or (m.shape != 'gauss' and abs(sh['shape_p'] - m.shape_par) > 1e-9):
        raise ValueError('%s %s %s: model shape %s %s, lab says %s %s' % (
            m.instrument, m.channel, cal_period, m.shape, m.shape_par, sh['shape'],
            sh['shape_p']))
    r = dict(instrument=m.instrument, channel=m.channel, cal_period=cal_period,
             cal_date_rad=rad, cal_date_irr=irr, valid_from=irr if m.channel == 'E' else rad,
             source=source, provisional=provisional, e_grid=e_grid if m.channel == 'E' else 'own',
             n_sequences=int(n_seq), c0=m.coeffs[0], c1=m.coeffs[1], c2=m.coeffs[2],
             cov00=cov[0, 0], cov01=cov[0, 1], cov02=cov[0, 2], cov11=cov[1, 1],
             cov12=cov[1, 2], cov22=cov[2, 2], lam_ref=m.lam_ref, lam_scale=m.lam_scale,
             lam_min=m.lam_min, lam_max=m.lam_max, chi2_nu=m.chi2_nu, offset=m.offset,
             offset_err=m.offset_err, note=note, shape=m.shape,
             shape_p=m.shape_par, shape_source=sh['shape_source'],
             shape_p_field=m.meta.get('shape_p_field', np.nan) if m.shape != 'gauss' else np.nan,
             fwhm_gauss_550=(gauss or m).fwhm(550.0), lab_epoch=sh['lab_epoch'])
    for lam in LAMS:
        r['fwhm_%d' % lam] = m.fwhm(lam)
        r['fwhm_err_%d' % lam] = m.fwhm_err(lam)
    lab = labcal.load_lab_srf()
    g = lab[(lab['sn'] == m.instrument[-6:]) & (lab['epoch'] == sh['lab_epoch']) &
            (lab['channel'] == ('E' if m.channel == 'E' else 'L'))].set_index('lam_ref')
    col = 'fwhm_sg' if m.shape == 'supergauss' else 'lab_fwhm'
    r['lab_fwhm_def'] = 'lab_sg_refit' if m.shape == 'supergauss' else 'lab'
    for k, lam in LAB_LINES.items():
        r['lab_minus_table_' + k] = float(g.loc[lam, col]) - float(m.fwhm(lam))
    return r


def _e_model(chans):
    """The E model of a Release 2 key: the lab-shape fit where there is one."""
    if 'E_sg' in chans:
        return srf.SRFModel.from_dict(chans['E_sg']), srf.SRFModel.from_dict(chans['E'])
    return srf.SRFModel.from_dict(chans['E']), None


def srf_rows():
    rows = []
    doc = json.load(open(os.path.join(DATA_DIR, 'release2_srf_models.json')))
    for key, chans in doc['models'].items():
        if '@' not in key:
            continue                                  # the plain keys alias the latest period
        e, eg = _e_model(chans)
        ms = {'E': e, 'Ld': srf.SRFModel.from_dict(chans['Ld']), 'E_gauss': eg or e}
        pair = []
        for ch in ('E', 'Ld'):
            mm = ms[ch].meta
            note = 'clear-sky median of L2B template fits'
            if ch == 'E' and eg is not None:
                note += ', super-Gaussian with p fixed at the lab value'
            pair.append(_row(ms[ch], 'release2_l2b', mm['cal_period'], True,
                             chans['E']['meta']['e_grid'], mm['n_sequences'], note=note,
                             gauss=eg if ch == 'E' else None))
        rows.append((pair, ms))
    veit = srf.load_srf_models(os.path.join(DATA_DIR, 'veit_srf_model.json'))
    ms = {'E': veit['E'], 'Ld': veit['Ld']}
    eg = None
    if labcal.srf_shape_for('122304', 'E', VEIT_CAL.split('/')[1])['shape'] != 'gauss':
        eg = ms['E']
        ms['E'] = srf.load_srf_models(os.path.join(DATA_DIR, 'veit_srf_model_lab_shape.json'))['E']
    ms['E_gauss'] = eg or ms['E']
    for m in ms.values():
        m.instrument = m.instrument or 'HYPSTAR_122304'
    note = 'one L1A sequence (VEIT 2026-06-04 08:45)'
    pair = [_row(ms[ch], 'veit_l1a', VEIT_CAL, True, 'own', 1,
                 note=note + (', super-Gaussian with p fixed at the lab value'
                              if ch == 'E' and eg is not None else ''),
                 gauss=eg if ch == 'E' else None) for ch in ('E', 'Ld')]
    rows.append((pair, ms))
    return rows


def lab_dfwhm(sn, epoch):
    """Lab Delta FWHM (median L - E over the 400-680 nm lines with S/N >= 10)."""
    s = labcal.load_lab_srf()
    g = s[(s['sn'] == sn) & (s['epoch'] == epoch)]
    p = g.pivot_table(index='lam_ref', columns='channel', values='lab_fwhm')
    weak = g.groupby('lam_ref')['low_snr'].any().reindex(p.index).values
    m = (p.index >= edinterp.DFWHM_BAND[0]) & (p.index <= edinterp.DFWHM_BAND[1]) & ~weak
    return float((p['L'] - p['E'])[m].median())


def add_lab_method(t):
    """Gate G1's rule on the lab Delta FWHM; for LAB_METHOD instruments the
    lab method replaces a disagreeing data method, with a note."""
    t = t.copy()
    t['lab_dfwhm'] = [lab_dfwhm(i[-6:], e) for i, e in zip(t['instrument'], t['lab_epoch'])]
    t['method_lab'] = np.where(t['lab_dfwhm'] >= edinterp.SRF_THRESHOLD - 1e-9, 'srf', 'linear')
    t['method_from'] = 'data'
    bad = t['method'] != t['method_lab']
    for k in t.index[bad]:
        print('METHOD DISAGREES: %s %s %s %s: data %s (delta_fwhm %.3f), lab %s (%.3f)'
              % tuple(t.loc[k, ['instrument', 'channel', 'cal_period', 'source', 'method',
                                'delta_fwhm', 'method_lab', 'lab_dfwhm']]))
    fix = bad & t['instrument'].isin(LAB_METHOD)
    if fix.any():
        t.loc[fix, 'note'] = t.loc[fix, 'note'] + '; method set from the lab (data gave ' + \
            t.loc[fix, 'method'] + ')'
        t.loc[fix, 'method'] = t.loc[fix, 'method_lab']
        t.loc[fix, 'method_from'] = 'lab'
        if 'method_l1a_est' in t:
            t['method_sensitive'] = t['method'] != t['method_l1a_est']
    return t


def add_method(rows, bias):
    out = []
    for pair, ms in rows:
        d = edinterp.delta_fwhm(ms['E_gauss'], ms['Ld'])          # Gaussian-equivalent
        meth = edinterp.choose_method(ms['E_gauss'], ms['Ld'])
        d_shaped = edinterp.delta_fwhm(ms['E'], ms['Ld'])
        l2 = pair[0]['source'] == 'release2_l2b'
        d_est = d + bias if l2 else d
        meth_est = ('srf' if d_est >= edinterp.SRF_THRESHOLD - 1e-9 else 'linear') if l2 else meth
        for r in pair:
            r.update(delta_fwhm=d, delta_fwhm_shaped=d_shaped, method=meth,
                     delta_fwhm_l1a_est=d_est,
                     method_l1a_est=meth_est, method_sensitive=meth != meth_est)
            out.append(r)
    return pd.DataFrame(out)


def add_scale(t):
    p = pd.read_parquet(os.path.join(ROOT, 'wavescale_per_sequence.parquet'))
    p = p[np.isfinite(p['shift'].astype(float))].copy()
    p.loc[p['source'] == 'VEIT L1A', 'cal_period'] = VEIT_CAL
    p['src'] = np.where(p['source'] == 'VEIT L1A', 'veit_l1a', 'release2_l2b')
    sem = lambda v: 1.2533 * v.std() / np.sqrt(len(v)) if len(v) > 1 else np.nan  # noqa: E731
    g = p.groupby(['instrument', 'channel', 'cal_period', 'src'])
    s = g.agg(scale_shift=('shift', 'median'), scale_stretch=('stretch', 'median'),
              scale_shift_err=('shift', sem), scale_stretch_err=('stretch', sem),
              scale_n=('shift', 'size'), scale_frac_ok=('ok', 'mean'),
              _se1=('shift_err', 'median'), _se2=('stretch_err', 'median')).reset_index()
    # one sequence: its own fit errors
    one = s['scale_n'] == 1
    s.loc[one, 'scale_shift_err'] = s.loc[one, '_se1']
    s.loc[one, 'scale_stretch_err'] = s.loc[one, '_se2']
    s = s.drop(columns=['_se1', '_se2']).rename(columns={'src': 'source'})
    return t.merge(s, on=['instrument', 'channel', 'cal_period', 'source'], how='left')


L1A_SOURCE = 'phase0b_l1a'
TABLE_CAL = os.path.join(DATA_DIR, 'srf_table_cal.csv')
COMPARE = os.path.join(WIGGLES_DIR, 'l1a_srf_table_compare.csv')
N_BOOT = 1000


def _equal(a):
    """Window medians with one weight for every window (0.05 nm: only a scale)."""
    return a.assign(fwhm_err=0.05, mu_err=0.05)


def _boot_dfwhm(e, ld, rng):
    """Bootstrap sd of delta_fwhm over the sequences, E and Ld drawn together."""
    E, L = (t.pivot_table(index='sequence_time', columns='lam_center', values='fwhm')
            for t in (e, ld))
    L = L.reindex(E.index)
    E, L = (w.loc[:, w.notna().all()] if len(w) < 5 else w for w in (E, L))
    lam = np.arange(edinterp.DFWHM_BAND[0], edinterp.DFWHM_BAND[1] + 0.5)

    def curve(w, i):
        y = np.nanmedian(w.values[i], axis=0)
        k = np.isfinite(y)
        return np.polyval(np.polyfit(w.columns.values[k] - 630.0, y[k], 2), lam - 630.0)
    d = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(E), len(E))
        d.append(np.median(curve(L, i) - curve(E, i)))
    return float(np.std(d))


def cal_inputs():
    """What :func:`l1a_rows` builds ``srf_table_cal.csv`` from: the clear ``cal`` half."""
    from hypernet.wiggles import l1a_shape
    f = pd.read_parquet(os.path.join(OUT, 'template_fits.parquet'))
    seqm = pd.read_parquet(os.path.join(OUT, 'srf_models.parquet'))
    sh = pd.read_csv(os.path.join(WIGGLES_DIR, 'l1a_shape.csv'))
    return dict(fits=f[f['in_table'].astype(bool) & (f['split'] == 'cal')],
                prof=pd.read_parquet(l1a_shape.PROFILES), seqm=seqm[seqm['in_table'].astype(bool)],
                rule=sh[(sh['test'] == 'rule') & (sh['channel'] == 'E')],
                note='clear cal-half L1A sequences, equal window weights', provisional=True)


def l1a_rows(fits, prof, seqm, rule, note, provisional):
    """(rows, models) per instrument x period, and the comparison columns of each row.

    ``fits``, ``prof``, ``seqm``: the window fits, shape profiles and per-sequence models of
    the sequences to use; ``rule``: task 8's shape rule on them (its p goes to
    ``shape_p_field``; the shape itself is the one JXP chose)."""
    from hypernet.wiggles import l1a_shape
    from hypernet.wiggles.l1a_pwv import P_FIELD_122304
    from hypernet.wiggles.phase1_instrument import _aggregate
    f = fits[fits['ok'].astype(bool) & (fits['fit'] == 'gauss')]
    seqm = seqm[seqm['method'] == 'template']
    sh = rule.set_index(['system_id', 'cal_period'])
    rng = np.random.default_rng(10)
    rows, extra = [], []
    for (inst, cal), g in f.groupby(['system_id', 'cal_period']):
        x = {c: g[g['channel'] == c] for c in ('E', 'Ld')}
        n = x['E']['sequence_time'].nunique()
        agg = {c: _aggregate(v) for c, v in x.items()}
        kw = dict(scale_cov=True, instrument=inst)
        gm = {c: srf.SRFModel.from_lines(c, _equal(a), **kw) for c, a in agg.items()}
        mad = {c: srf.SRFModel.from_lines(c, a, **kw) for c, a in agg.items()}
        E, shape = gm['E'], None
        if inst in l1a_shape.NARROW:
            field = inst.endswith('122304')
            p = P_FIELD_122304 if field else labcal.srf_shape_for(
                inst, 'E', cal.split('/')[1])['shape_p']
            E = l1a_shape.width_model(prof, inst, cal, 'E', p)
            E.offset, E.offset_err = gm['E'].offset, gm['E'].offset_err
            E.meta = dict(shape_p_field=float(sh.loc[(inst, cal), 'p']))
            shape = (p, 'field' if field else 'lab')
        ms = {'E': E, 'Ld': gm['Ld'], 'E_gauss': gm['E']}
        pair = [_row(ms[c], L1A_SOURCE, cal, provisional, 'own', n, gauss=gm['E'] if c == 'E' else None,
                     shape=shape if c == 'E' else None,
                     note=note + (', super-Gaussian E with p from the %s' % shape[1]
                                  if c == 'E' and shape else '')) for c in ('E', 'Ld')]
        err = _boot_dfwhm(x['E'], x['Ld'], rng)
        for c, r in zip(('E', 'Ld'), pair):
            r['delta_fwhm_err'] = err
            q = seqm[(seqm['system_id'] == inst) & (seqm['cal_period'] == cal) &
                     (seqm['channel'] == c)]
            q = [srf.fwhm_at(550.0, z[['c0', 'c1', 'c2']].values.astype(float), z['lam_ref'],
                             z['lam_scale']) for _, z in q.iterrows() if z['shape'] == 'gauss']
            lab = labcal.load_lab_srf()
            lab = lab[(lab['sn'] == inst[-6:]) & (lab['epoch'] == r['lab_epoch']) &
                      (lab['channel'] == ('E' if c == 'E' else 'L'))].set_index('lam_ref')
            extra.append(dict(
                instrument=inst, cal_period=cal, channel=c, n_windows=len(agg[c]),
                fwhm_gauss_550=float(gm[c].fwhm(550.0)), fwhm_gauss_550_err=float(gm[c].fwhm_err(550.0)),
                fwhm_gauss_550_mad=float(mad[c].fwhm(550.0)), fwhm_550_seq=float(np.median(q)),
                delta_fwhm_mad=edinterp.delta_fwhm(mad['E'], mad['Ld']),
                **{'lab_minus_gauss_' + k: float(lab.loc[v, 'lab_fwhm'] - gm[c].fwhm(v))
                   for k, v in LAB_LINES.items()}))
        rows.append((pair, ms))
    return rows, pd.DataFrame(extra)


def l1a_scale(t, p=None):
    """The scale fallbacks: medians over the sequences of ``p`` (default: clear ``cal``)."""
    if p is None:
        from hypernet.wiggles.phase2_wavescale import L1A_SCALES
        p = pd.read_parquet(L1A_SCALES)
        p = p[p['in_table'].astype(bool)]
    p = p[np.isfinite(p['shift'])]
    sem = lambda v: 1.2533 * v.std() / np.sqrt(len(v))  # noqa: E731
    s = p.groupby(['instrument', 'channel', 'cal_period']).agg(
        scale_shift=('shift', 'median'), scale_stretch=('stretch', 'median'),
        scale_shift_err=('shift', sem), scale_stretch_err=('stretch', sem),
        scale_n=('shift', 'size'), scale_frac_ok=('ok', 'mean')).reset_index()
    return t.merge(s, on=['instrument', 'channel', 'cal_period'], how='left', validate='1:1')


def l1a_compare(t, extra):
    k = ['instrument', 'cal_period', 'channel']
    old = pd.read_csv(TABLE_L2)
    both = ['source', 'n_sequences', 'shape_p', 'fwhm_400', 'fwhm_550', 'fwhm_700', 'fwhm_gauss_550',
            'fwhm_err_550', 'delta_fwhm', 'method', 'method_from', 'scale_shift', 'scale_stretch']
    c = t[k + both + ['delta_fwhm_err', 'lab_dfwhm', 'method_lab', 'lab_minus_table_436',
                      'lab_minus_table_546']].drop(columns=['source', 'fwhm_gauss_550'])
    c = c.merge(extra, on=k, validate='1:1').merge(
        old[k + both].rename(columns={b: 'l2_' + b for b in both}), on=k, how='left')
    c['d_gauss_550'] = c['fwhm_gauss_550'] - c['l2_fwhm_gauss_550']
    c['d_delta_fwhm'] = c['delta_fwhm'] - c['l2_delta_fwhm']
    c['d_shift'] = c['scale_shift'] - c['l2_scale_shift']
    c['d_stretch'] = c['scale_stretch'] - c['l2_scale_stretch']
    c['class_flip'] = c['method'] != c['l2_method']
    return c.sort_values(['instrument', 'cal_period', 'l2_source', 'channel']).reset_index(drop=True)


def l1a_table(inputs, scales=None):
    """The L1A table and the comparison columns of its rows."""
    rows, extra = l1a_rows(**inputs)
    for pair, ms in rows:
        d = edinterp.delta_fwhm(ms['E_gauss'], ms['Ld'])          # Gaussian-equivalent
        for r in pair:
            r.update(delta_fwhm=d, delta_fwhm_shaped=edinterp.delta_fwhm(ms['E'], ms['Ld']),
                     method=edinterp.choose_method(ms['E_gauss'], ms['Ld']))
    t = add_lab_method(l1a_scale(pd.DataFrame([r for pair, _ in rows for r in pair]), scales))
    return t.sort_values(['instrument', 'valid_from', 'channel']).reset_index(drop=True), extra


def l1a_main():
    t, extra = l1a_table(cal_inputs())
    t.to_csv(TABLE_CAL, index=False, float_format='%.6g')
    c = l1a_compare(t, extra)
    c.to_csv(COMPARE, index=False, float_format='%.4g')
    pd.set_option('display.width', 250, 'display.max_columns', 60)
    print(t[['instrument', 'channel', 'cal_period', 'n_sequences', 'shape_p', 'shape_source',
             'fwhm_400', 'fwhm_550', 'fwhm_700', 'fwhm_err_550', 'fwhm_gauss_550', 'delta_fwhm',
             'delta_fwhm_err', 'delta_fwhm_shaped', 'method', 'method_from', 'scale_shift',
             'scale_shift_err', 'scale_stretch', 'scale_stretch_err', 'scale_frac_ok']]
          .round(3).to_string())
    print('\nagainst the L2 table')
    print(c[['instrument', 'channel', 'cal_period', 'l2_source', 'fwhm_gauss_550',
             'l2_fwhm_gauss_550', 'd_gauss_550', 'fwhm_550', 'l2_fwhm_550', 'd_shift', 'd_stretch',
             'fwhm_gauss_550_mad', 'fwhm_550_seq', 'n_windows', 'lab_minus_gauss_405',
             'lab_minus_gauss_436', 'lab_minus_gauss_546']].round(3).to_string())
    print(c[c['channel'] == 'E'][['instrument', 'cal_period', 'l2_source', 'n_sequences', 'delta_fwhm',
                                  'delta_fwhm_err', 'delta_fwhm_mad', 'l2_delta_fwhm', 'lab_dfwhm',
                                  'method', 'l2_method', 'l2_method_from', 'method_lab',
                                  'class_flip']].round(3).to_string())
    print('class flips: %d' % c['class_flip'].sum())
    e = c[(c['channel'] == 'E') & (c['l2_source'] == 'release2_l2b')]
    print('|delta_fwhm - lab|, mean of %d pairs: L1A %.3f, L2 %.3f nm' % (
        len(e), (e['delta_fwhm'] - e['lab_dfwhm']).abs().mean(),
        (e['l2_delta_fwhm'] - e['lab_dfwhm']).abs().mean()))
    u = c[c['l2_source'] == 'release2_l2b']
    print('L1A - L2 at 550 nm (Gaussian): median %.3f, largest %.3f nm' % (
        u['d_gauss_550'].median(), u['d_gauss_550'].abs().max()))
    for k in LAB_LINES:
        v = u.groupby('channel')['lab_minus_gauss_' + k]
        print('lab - L1A (Gaussian) at %s nm: E %.3f (%.3f to %.3f), Ld %.3f (%.3f to %.3f)' % (
            (k,) + tuple(x for h in ('E', 'Ld') for x in v.agg(['median', 'min', 'max']).loc[h])))
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description='The SRF table')
    ap.add_argument('--l1a', action='store_true', help='srf_table_cal.csv from L1A, cal half')
    if ap.parse_args(argv).l1a:
        return l1a_main()
    bias = l2_bias()
    t = add_lab_method(add_scale(add_method(srf_rows(), bias)))
    t = t.sort_values(['instrument', 'valid_from', 'channel', 'source']).reset_index(drop=True)
    path = TABLE_L2
    t.to_csv(path, index=False, float_format='%.6g')
    pd.set_option('display.width', 250)
    print('L2-vs-L1A delta_fwhm bias (VEIT, 400-680 nm): +%.3f nm' % bias)
    cols = ['instrument', 'channel', 'cal_period', 'source', 'n_sequences', 'shape', 'shape_p',
            'shape_p_field', 'fwhm_550', 'fwhm_gauss_550', 'delta_fwhm', 'delta_fwhm_shaped',
            'method', 'method_lab',
            'method_from', 'delta_fwhm_l1a_est', 'method_l1a_est', 'method_sensitive',
            'lab_minus_table_436', 'lab_minus_table_546', 'scale_shift', 'scale_stretch',
            'scale_n']
    print(t[cols].to_string(index=False, float_format='%.3f'))
    print('wrote', path)
    return t


if __name__ == '__main__':
    main()
