"""The hold-out split and SRF-table set of ``hypernet.wiggles.phase0b_index``."""
import os

import pandas as pd

from hypernet.wiggles import WIGGLES_DIR
from hypernet.wiggles import phase0b_index as ix


def _index():
    rows = []
    for row, inst, skies in (('A', 'X', ['clear'] * 7),
                             ('B', 'Y', ['clear', 'clear', 'cloudy', 'clear', 'cloudy']),
                             ('C', 'Z', ['clear', 'clear', 'broken'])):
        for k, s in enumerate(skies):
            rows.append(dict(row=row, system_id=inst, cal_period='p', sky=s, status='delivered',
                             sequence_time='2024010%dT1000' % (k + 1), sza_l1a=30.0 + k))
    rows.append(dict(row=None, system_id='X', cal_period='p', sky='clear', status='extra',
                     sequence_time='20240101T1200', sza_l1a=30.0))
    rows.append(dict(row='A', system_id=None, cal_period='p', sky=None, status='missing',
                     sequence_time='20240101T0900', sza_l1a=None))
    # shuffled: the split must not depend on the row order
    return pd.DataFrame(rows).sample(frac=1, random_state=1).reset_index(drop=True)


def test_assign_split_alternates_in_time():
    d = _index()
    d['split'] = ix.assign_split(d)
    a = d[(d['row'] == 'A') & (d['status'] == 'delivered')].sort_values('sequence_time')
    assert a['split'].tolist() == ['cal', 'test', 'cal', 'test', 'cal', 'test', 'cal']
    assert (d.loc[d['status'] != 'delivered', 'split'] == 'none').all()


def test_table_set_flags_short_groups():
    d = _index()
    d['split'] = ix.assign_split(d)
    d['in_table'], d['table_flag'], g = ix.table_set(d)
    g = g.set_index('system_id')
    assert g['flag'].to_dict() == {'X': '', 'Y': 'cloudy_added', 'Z': 'too_few'}
    assert g['n_table'].to_dict() == {'X': 4, 'Y': 3, 'Z': 1}
    t = d[d['in_table']]
    assert (t['split'] == 'cal').all() and t['sky'].isin(['clear', 'cloudy']).all()


def test_committed_split():
    s = pd.read_csv(os.path.join(WIGGLES_DIR, 'l1a_split.csv'), dtype=str)
    assert len(s) == 224 and not s.duplicated(['site', 'sequence_time']).any()
    s['status'] = 'delivered'
    assert (ix.assign_split(s) == s['split']).all()
