import numpy as np
import pandas as pd
import pytest


def saige_regions():
    # SAIGE exwas regions columns: p_value is the SKAT-O p, p_value_burden the burden p
    return pd.DataFrame({
        'gene': ['G1', 'G2'], 'annot': ['pLoF', 'pLoF'], 'max_maf': [0.01, 0.01],
        'p_value': [0.5, 0.6], 'p_value_burden': [0.01, 0.02], 'beta_burden': [0.1, 0.2],
        'se_burden': [0.05, 0.1], 'p_value_skat': [0.3, 0.4], 'mac': [10, 20], 'N': [100, 100],
    })


REGIONS_MAP = {'region': 'gene', 'annot_group': 'annot', 'max_maf': 'max_maf', 'n': 'N', 'n_case': 'N_case',
               'n_control': 'N_ctrl', 'beta': 'beta_burden', 'se': 'se_burden', 'p_value': 'p_value_burden',
               'p_skat': 'p_value_skat'}


def test_read_colnames_skips_null(munge, tmp_path):
    f = tmp_path / 'c.txt'
    f.write_text('region=gene\np_skato=null\np_skat=\nn=N\n')
    assert munge.read_colnames(f) == {'region': 'gene', 'n': 'N'}


def test_regions_burden_does_not_collide_with_saige_p_value(munge):
    out = munge.munge(saige_regions(), REGIONS_MAP, is_singles=False)
    assert list(out.columns).count('p_burden') == 1
    assert out['p_burden'].tolist() == [0.01, 0.02]
    assert out['p_skat'].tolist() == [0.3, 0.4]
    # unmapped SAIGE columns pass through (mac is used by the MAC filter)
    assert out['mac'].tolist() == [10, 20]
    # missing sample-size columns are added as NA
    assert out['n_case'].isna().all() and out['n_control'].isna().all()


def test_skato_can_use_saige_p_value(munge):
    m = dict(REGIONS_MAP, p_skato='p_value')
    out = munge.munge(saige_regions(), m, is_singles=False)
    assert out['p_skato'].tolist() == [0.5, 0.6]
    assert out['p_burden'].tolist() == [0.01, 0.02]


def test_singles_drops_ultra_rare_rows(munge):
    df = pd.DataFrame({'chromosome': ['chr1', 'UR'], 'base_pair_location': ['10', 'UR'], 'effect_allele': ['A', 'A'],
                       'other_allele': ['C', 'C'], 'beta': [0.1, 0.2], 'standard_error': [0.1, 0.1],
                       'p_value': [0.3, 0.4], 'n': [50, 50]})
    m = {'chr': 'chromosome', 'pos': 'base_pair_location', 'effect_allele': 'effect_allele',
         'other_allele': 'other_allele', 'n': 'n', 'beta': 'beta', 'se': 'standard_error', 'p_value': 'p_value'}
    out = munge.munge(df, m, is_singles=True)
    assert len(out) == 1
    assert {'p_single', 'beta_single', 'se_single'} <= set(out.columns)


def test_missing_info_column_exits(munge):
    with pytest.raises(SystemExit):
        munge.munge(saige_regions().drop(columns='annot'), REGIONS_MAP, is_singles=False)


def test_partial_effect_columns_exit(munge):
    with pytest.raises(SystemExit):
        munge.munge(saige_regions().drop(columns='se_burden'), REGIONS_MAP, is_singles=False)


def test_unmapped_saige_burden_columns_are_not_burden_effects(munge):
    # burden_cols = null: SAIGE's beta_burden / se_burden must not look like a partial burden mapping
    m = {k: v for k, v in REGIONS_MAP.items() if k not in ('beta', 'se', 'p_value')}
    out = munge.munge(saige_regions(), m, is_singles=False)
    assert not any('burden' in c for c in out.columns)
    assert out['p_skat'].tolist() == [0.3, 0.4]
