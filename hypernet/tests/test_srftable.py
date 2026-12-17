"""Tests for :mod:`hypernet.srftable` and the committed ``hypernet/data/srf_table.csv``
(Phase 2 task 6).  Tier 1: the CSV ships with the package."""
import numpy as np
import pandas as pd
import pytest

from hypernet import edinterp, srfcal, srftable

INSTRUMENTS = ('HYPSTAR_120242', 'HYPSTAR_121222', 'HYPSTAR_121231', 'HYPSTAR_122302',
               'HYPSTAR_122303', 'HYPSTAR_122304', 'HYPSTAR_122305')


def test_table_contents():
    t = srftable.load_srf_table()
    need = {'instrument', 'channel', 'cal_period', 'valid_from', 'source', 'provisional',
            'c0', 'c1', 'c2', 'cov00', 'cov11', 'cov22', 'offset', 'offset_err',
            'n_sequences', 'delta_fwhm', 'method', 'scale_shift', 'scale_stretch'}
    assert need <= set(t.columns)
    assert set(t['instrument']) == set(INSTRUMENTS) and set(t['channel']) == {'E', 'Ld'}
    assert not t['provisional'].any() and (t['source'] == 'phase0b_l1a').all()
    assert set(t['source']) <= set(srftable.SOURCE_RANK)
    assert t['fwhm_550'].between(1.8, 3.2).all()
    assert t['method'].isin(edinterp.METHODS).all()
    # the G1 rule on the Gaussian-equivalent delta_fwhm, row by row, and one method per
    # E/Ld pair; no row needs the lab to overrule it (122303 did in the L2 table)
    rule = np.where(t['delta_fwhm'] >= edinterp.SRF_THRESHOLD - 1e-9, 'srf', 'linear')
    assert (t['method_from'] == 'data').all() and (t['method'] == rule).all()
    assert (t['method'] == t['method_lab']).all()           # lab and table now agree
    assert (t.groupby(['instrument', 'cal_period', 'source'])['method'].nunique() == 1).all()
    # valid_from is the channel's own calibration date
    e, ld = t[t['channel'] == 'E'], t[t['channel'] == 'Ld']
    assert (e['valid_from'] == pd.to_datetime(e['cal_date_irr'])).all()
    assert (ld['valid_from'] == pd.to_datetime(ld['cal_date_rad'])).all()


def test_rows_carry_their_provenance():
    import os
    t = srftable.load_srf_table()
    q = pd.read_csv(os.path.join(os.path.dirname(srftable.table_path()),
                                 'srf_table_sequences.csv'))
    assert len(q) == 165 and not q.duplicated(['site_code', 'sequence_time', 'instrument']).any()
    n = q.groupby(['instrument', 'cal_period']).size()
    for _, r in t.iterrows():
        g = q[(q['instrument'] == r['instrument']) & (q['cal_period'] == r['cal_period'])]
        assert r['n_sequences'] == r['n_cal'] + r['n_test'] == n[r['instrument'], r['cal_period']]
        assert (r['first_sequence'], r['last_sequence']) == (g['sequence_time'].min(),
                                                             g['sequence_time'].max())
        assert r['sites'] == '+'.join(sorted(set(g['site_code'])))


def test_covariances_are_valid():
    t = srftable.load_srf_table()
    for _, r in t.iterrows():
        m = srftable.model_from_row(r)
        assert np.all(np.linalg.eigvalsh(m.cov) > -1e-12), r['instrument']
        assert m.fwhm(550.0) == pytest.approx(r['fwhm_550'], rel=1e-5)


def test_srf_for_dates_and_preference():
    m = srftable.srf_for('HYPSTAR_122304', 'E', '20260604T0845')
    assert m.meta['source'] == 'phase0b_l1a' and not m.meta['provisional']
    # among sources of one period, L1A is preferred over L2B
    old_table = srftable.load_srf_table(srftable.table_path().replace('.csv', '_pre_l1a.csv'))
    assert srftable.srf_for('HYPSTAR_122304', 'E', '20260604T0845',
                            old_table).meta['source'] == 'veit_l1a'
    assert m.meta['cal_period'] == '2024-11-08/2024-11-12'
    old = srftable.srf_for('HYPSTAR_122304', 'E', '2024-01-01')
    assert old.meta['cal_period'] == '2023-01-27/2023-01-25'
    # between the RAD (11-08) and IRR (11-12) calibrations: Ld new, E old
    assert srftable.srf_for('HYPSTAR_122304', 'Ld', '2024-11-10').meta['cal_period'] == \
        '2024-11-08/2024-11-12'
    assert srftable.srf_for('HYPSTAR_122304', 'E', '2024-11-10').meta['cal_period'] == \
        '2023-01-27/2023-01-25'
    with pytest.raises(KeyError):
        srftable.srf_for('HYPSTAR_122304', 'E', '2019-01-01')
    with pytest.raises(KeyError):
        srftable.srf_for('HYPSTAR_999999', 'E', '2025-01-01')


def test_method_for_matches_the_rule():
    assert srftable.method_for('HYPSTAR_122304', '2025-06-01') == 'srf'
    assert srftable.method_for('HYPSTAR_122305', '2025-06-01') == 'linear'
    assert srftable.method_for('HYPSTAR_122303', '2025-06-01') == 'linear'
    t = srftable.load_srf_table()
    for inst in INSTRUMENTS:
        r = srftable.row_for(inst, 'E', '2026-01-01')
        ld = srftable.srf_for(inst, 'Ld', '2026-01-01')
        if r['method_from'] != 'data' or r['cal_period'] != ld.meta['cal_period']:
            continue
        # G1 is applied to the Gaussian-equivalent E width (fwhm_gauss_550 is its value)
        assert (r['delta_fwhm'] >= edinterp.SRF_THRESHOLD) == \
            (srftable.method_for(inst, '2026-01-01') == 'srf')
    assert len(t) == 18


def test_rows_carry_the_chosen_shape():
    """Gate G0: super-Gaussian E with the lab p on 120242 and 122302 and 2.46 from the field
    on 122304; Gaussian elsewhere; the SRFModel and so the convolution honour it."""
    from hypernet import labcal, srf
    t = srftable.load_srf_table()
    assert (t['e_grid'] == 'own').all()
    sg = t['shape'] == 'supergauss'
    assert set(t.loc[sg, 'instrument']) == {'HYPSTAR_120242', 'HYPSTAR_122302',
                                            'HYPSTAR_122304'}
    assert (t.loc[sg, 'channel'] == 'E').all() and (t.loc[~sg, 'shape'] == 'gauss').all()
    for _, r in t[sg].iterrows():
        field = r['instrument'] == 'HYPSTAR_122304'
        p = 2.46 if field else labcal.srf_shape_for(r['instrument'], 'E',
                                                    r['cal_date_irr'])['shape_p']
        assert r['shape_source'] == ('field' if field else 'lab')
        assert r['shape_p'] == pytest.approx(p, abs=1e-5)               # %.6g in the CSV
        assert r['fwhm_550'] > r['fwhm_gauss_550']        # a flat top's FWHM exceeds its
    m = srftable.srf_for('HYPSTAR_122304', 'E', '2026-01-01')       # Gaussian-equivalent
    assert m.shape == 'supergauss' and m.shape_par == 2.46
    assert srftable.srf_for('HYPSTAR_122305', 'E', '2026-01-01').shape == 'gauss'
    k = srf.srf_key(m)
    assert 'supergauss' in k
    # lab validation, like with like, within 0.3 nm at the clean lines
    assert t[['lab_minus_table_436', 'lab_minus_table_546']].abs().max().max() < 0.3


def test_scale_for():
    s = srftable.scale_for('HYPSTAR_122302', 'E', '2024-06-01')
    assert s['ok'] and s['n'] >= 10 and abs(s['shift']) < 0.1 and abs(s['stretch']) < 0.15
    assert s['shift_err'] < 0.02
    wav = np.array([390.0, 630.0, 870.0])
    corr = srfcal.correct_wavelengths(wav, s)
    np.testing.assert_allclose(corr - wav, [s['shift'] - s['stretch'], s['shift'],
                                            s['shift'] + s['stretch']])
    use, src = srfcal.scale_or_fallback(dict(ok=False), s)
    assert use is s and src == 'fallback'


def test_g0_switches():
    assert srftable.TABLE_IS_DEFAULT and not srftable.APPLY_CENTROID_OFFSET


def _cal():
    import os
    return srftable.load_srf_table(os.path.join(os.path.dirname(srftable.table_path()),
                                                'srf_table_cal.csv'))


def test_l1a_cal_table():
    """L1A prompts task 10: the cal-half table, beside an unchanged srf_table.csv."""
    from hypernet import labcal
    t = _cal()
    assert len(t) == 18 and set(t['instrument']) == set(INSTRUMENTS)
    assert (t['source'] == 'phase0b_l1a').all() and t['provisional'].all()
    assert not {'method_sensitive', 'delta_fwhm_l1a_est', 'method_l1a_est'} & set(t.columns)
    assert t['fwhm_550'].between(1.8, 3.2).all() and (t['lam_max'] == 865.0).all()
    e = t[t['channel'] == 'E'].set_index(['instrument', 'cal_period'])
    ld = t[t['channel'] == 'Ld'].set_index(['instrument', 'cal_period'])
    assert e['n_sequences'].sum() == 83 and (ld['shape'] == 'gauss').all()
    # the method follows the Gaussian-equivalent delta_fwhm, on one value per pair
    assert (e['delta_fwhm'] == ld['delta_fwhm']).all() and (e['method_from'] == 'data').all()
    assert ((e['delta_fwhm'] >= edinterp.SRF_THRESHOLD) == (e['method'] == 'srf')).all()
    assert (ld['method'] == e['method']).all()
    for (inst, cal), r in e.iterrows():
        sn = inst[-6:]
        if sn == '122304':
            assert r['shape_source'] == 'field' and r['shape_p'] == 2.46
        elif sn in ('120242', '122302'):
            p = labcal.srf_shape_for(inst, 'E', r['cal_date_irr'])['shape_p']
            assert r['shape_source'] == 'lab' and r['shape_p'] == pytest.approx(p, abs=1e-5)
        else:
            assert r['shape'] == 'gauss'
        assert (r['method'] == 'srf') == (sn in ('120242', '122302', '122304'))


def test_l1a_cal_table_lookups():
    t = _cal()
    m = srftable.srf_for('HYPSTAR_122304', 'E', '2025-06-01', t)
    assert (m.shape, m.shape_par) == ('supergauss', 2.46) and m.fwhm(550.0) < 2.6
    s = srftable.scale_for('HYPSTAR_122304', 'E', '2025-06-01', t)
    assert s['ok'] and s['n'] == 12 and s['shift_err'] < 0.01
    assert srftable.method_for('HYPSTAR_122303', '2025-06-01', t) == 'linear'
    for _, r in t.iterrows():
        assert np.all(np.linalg.eigvalsh(srftable.model_from_row(r).cov) > -1e-12)
