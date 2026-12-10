import gzip
import io

import numpy as np
import pandas as pd
import pytest
from scipy.stats import chi2, norm

INFO = ['region', 'annot_group', 'max_maf']


def two_cohorts():
    return pd.DataFrame({
        'region': ['G1', 'G1'], 'annot_group': ['pLoF', 'pLoF'], 'max_maf': [0.01, 0.01],
        'cohort': ['A', 'B'], 'p_burden': [0.04, 0.2], 'beta_burden': [0.2, 0.4], 'se_burden': [0.1, 0.2],
        'n_eff': [100.0, 400.0],
    })


def test_stouffer_matches_hand_calculation(meta):
    res = meta.perform_two_tailed_stouffers_meta(two_cohorts(), INFO)
    z = (10 * -norm.ppf(0.02) + 20 * -norm.ppf(0.1)) / np.sqrt(500)
    assert res['p_burden_stouffer_meta'].iloc[0] == pytest.approx(2 * norm.cdf(-z))
    assert res['p_burden_stouffer_N_eff'].iloc[0] == 500
    assert res['p_burden_stouffer_N_studies'].iloc[0] == 2


def test_inverse_variance_matches_hand_calculation(meta):
    res = meta.perform_inv_var_weighted_meta(two_cohorts(), INFO, is_singles=False)
    beta, se = 30 / 125, np.sqrt(1 / 125)
    assert res['beta_burden_inv_var_meta'].iloc[0] == pytest.approx(beta)
    assert res['se_burden_inv_var_meta'].iloc[0] == pytest.approx(se)
    assert res['p_burden_inv_var_meta'].iloc[0] == pytest.approx(2 * norm.sf(beta / se))
    assert res['N_studies_inv_var_meta'].iloc[0] == 2


def test_heterogeneity_is_cochrans_q(meta):
    # weights 1/se^2 = 100, 25 around the inverse-variance mean; df = number of studies - 1
    res = meta.perform_chi_sq_heterogeneity_meta(two_cohorts(), INFO, is_singles=False)
    mean = (100 * 0.2 + 25 * 0.4) / 125
    q = 100 * (0.2 - mean) ** 2 + 25 * (0.4 - mean) ** 2
    assert res['p_burden_chi2_stat'].iloc[0] == pytest.approx(q)
    assert res['p_burden_heterogeneity'].iloc[0] == pytest.approx(chi2.sf(q, 1))


def test_counts_sum_to_na_when_no_cohort_has_them(meta):
    df = two_cohorts().assign(n=[100, 400], n_case=np.nan, mac=[3, 4])
    res = meta.aggregate_counts_and_freqs(df, INFO, is_singles=False)
    assert res['mac_meta'].iloc[0] == 7
    assert res['n_meta'].iloc[0] == 500
    assert np.isnan(res['n_case_meta'].iloc[0])


def test_region_thresholds(meta):
    idx = pd.MultiIndex.from_tuples([('G1', 'pLoF', 0.01), ('G2', 'pLoF', 0.01), ('G3', 'missense', 0.01)], names=INFO)
    df = pd.DataFrame({'p_burden_stouffer_meta': [1e-4, 0.5, 0.02]}, index=idx)
    out = meta.apply_p_thresholds(df, False, ['p_burden_stouffer_meta'], 1e-3)
    assert out.index.get_level_values('region').tolist() == ['G1', 'G3']
    assert out.loc[('G3', 'missense', 0.01), 'threshold_genes_per_annot'] == pytest.approx(0.05)
    assert bool(out.loc[('G3', 'missense', 0.01), 'pass_genes_per_annot']) is True
    assert bool(out.loc[('G3', 'missense', 0.01), 'pass_sug']) is False


def test_empty_cohort_file_is_skipped(meta, tmp_path):
    # A small cohort can have no variants left after munging: its file has only a header.
    # pandas reads those columns as object, which used to turn the combined p-values into
    # object and crash the Stouffer test (scipy ndtri TypeError).
    hdr = 'chr\tpos\teffect_allele\tother_allele\tp_single\tn\tn_case\tn_control\n'
    full = tmp_path / 'PMBB_AFR_M.CV_401.munged_meta_singles.txt.gz'
    other = tmp_path / 'PMBB_EUR_M.CV_401.munged_meta_singles.txt.gz'
    empty = tmp_path / 'PMBB_SAS_M.CV_401.munged_meta_singles.txt.gz'
    pd.read_table(io.StringIO(hdr + '1\t10\tA\tG\t0.04\t300\t100\t200\n')).to_csv(full, sep='\t', index=False)
    pd.read_table(io.StringIO(hdr + '1\t10\tA\tG\t0.2\t1200\t400\t800\n')).to_csv(other, sep='\t', index=False)
    empty.write_bytes(gzip.compress(hdr.encode()))
    info = ['chr', 'pos', 'effect_allele', 'other_allele']
    ss = meta.read_sumstats([str(full), str(empty), str(other)], 'CV_401', info)
    assert sorted(ss['cohort'].unique()) == ['PMBB_AFR_M', 'PMBB_EUR_M']
    assert ss['p_single'].dtype == float
    ss['n_eff'] = 2 / ((1 / ss['n_control']) + (1 / ss['n_case']))
    res = meta.perform_two_tailed_stouffers_meta(ss, info)
    assert res['p_single_stouffer_N_studies'].iloc[0] == 2
