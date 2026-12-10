#!/usr/bin/env python3
"""Meta-analyze one (analysis, phenotype) across cohorts: ExWAS gene-region or single-variant tests.

Inputs are the munged per-cohort files (<cohort>.<pheno>.munged_meta_{regions,singles}.txt.gz).
Always runs a sample-size weighted Stouffer test on every p-value column present (p_single,
p_burden, p_skat, p_skato); when effect sizes are present it also runs an inverse-variance
weighted meta-analysis and a chi-square heterogeneity test.
"""
import argparse as ap
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

# gzip without a timestamp, so reruns give byte-identical files
GZIP = {'method': 'gzip', 'mtime': 0}

def make_arg_parser():
    parser = ap.ArgumentParser()

    # All Required Args:
    parser.add_argument('--sumstats', '-s', nargs='+', help='List of summary stats files to be meta-analyzed')
    parser.add_argument('--singles', required=False, action='store_true', help='Use flag if doing single-variant tests')
    parser.add_argument('--analysis', '-a', required=True, help='The name of the meta-analysis group')
    parser.add_argument('--pheno', '-p', required=True, help='The name of the phenotype')
    parser.add_argument('--pthresh', required=True, help='The p-value threshold for filtering top hits', type=float)
    parser.add_argument('--geneFile', required=False, help='File with at least four columns: gene_id, chromosome, seq_region_start, seq_region_end, gene_symbol')
    parser.add_argument('-o', '--outDir', default='./', help='Path to output directory. Default: current working directory')
    parser.add_argument('--output_test_counts', required=True, help='Output file for number of tests performed')
    parser.add_argument('--min_mac', type=float, default=0, help='Minimum aggregate MAC for a test to be included')
    parser.add_argument('--min_cc_mac', type=float, default=0, help='Minimum case/control MAC for binary phenotypes')
    parser.add_argument('--group_files', nargs='+', required=False, help='SAIGE group files for variant annotation mapping')

    return parser

def parse_group_files(group_files, target_variants=None):
    if not group_files:
        return {}
    
    var_map = defaultdict(list)
    for g_file in group_files:
        print(f"Filtering group file for annotations: {g_file}")
        pending_vars = {}
        with open(g_file, 'r') as f:
            for line in f:
                parts = line.split()  # SAIGE group files may be tab- or space-separated
                if len(parts) < 3: continue
                gene_id, line_type, values = parts[0], parts[1], parts[2:]
                if line_type == 'var':
                    pending_vars[gene_id] = values
                elif line_type == 'anno':
                    if gene_id in pending_vars:
                        for v, anno in zip(pending_vars[gene_id], values):
                            if target_variants is None or v in target_variants:
                                var_map[v].append(f"{gene_id}:{anno}")
                        del pending_vars[gene_id]
    
    return {v: f"({','.join(annos)})" for v, annos in var_map.items()}

def perform_two_tailed_stouffers_meta(all_sumstats, group_info_cols):
    print('\nDoing Stouffer Test')
    all_sumstats = all_sumstats.copy()

    # Detect which p-value columns were provided
    all_p_cols = ['p_single', 'p_burden', 'p_skat', 'p_skato']
    use_p_cols = [c for c in all_p_cols if c in all_sumstats.columns]
    input_p_cols = [f'{c}_input' for c in use_p_cols]

    # Divide by two because the association test p-values are two-sided
    all_sumstats[input_p_cols] = all_sumstats[use_p_cols].values / 2

    # Set up an empty DataFrame to hold results
    meta_results = pd.DataFrame(dtype=float, index=pd.MultiIndex.from_frame(all_sumstats[group_info_cols].drop_duplicates()))

    # Iterate over p-value columns to be tested
    for p_col in input_p_cols:
        # Transform into two dimensions
        # Rows = Unique combinations of info columns
        # Columns = Cohorts
        p_vals_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=p_col)
        n_eff_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='n_eff')

        # Z Score = SQRT(N effective) * (P to Z normal distribution function)
        weighted_Z_2D = (n_eff_2D ** 0.5) * -norm.ppf(p_vals_2D)

        # Get the overall Z Score
        # Sum weighted Z and N_effective across each row
        # Then divide
        weighted_Z_sum = weighted_Z_2D.sum(axis=1)
        n_eff_sum = n_eff_2D.sum(axis=1)
        overall_Z = weighted_Z_sum / (n_eff_sum ** 0.5)

        # Get the P-value from the overall Z
        meta_p_col = p_col.replace('_input', '_stouffer_meta')
        meta_results.loc[overall_Z.index, meta_p_col] = 2 * norm.cdf(-overall_Z.astype(float))

        # Save the effective sample size and the number of studies included
        n_eff_col = p_col.replace('_input', '_stouffer_N_eff')
        meta_results[n_eff_col] = n_eff_sum.values
        n_studies_col = p_col.replace('_input', '_stouffer_N_studies')
        meta_results[n_studies_col] = p_vals_2D.count(axis=1).values

    return meta_results

def perform_inv_var_weighted_meta(all_sumstats, group_info_cols, is_singles):
    print('\nDoing Inverse Variance Weighted Test')
    all_sumstats = all_sumstats.copy()
    meta_results = pd.DataFrame(dtype=float, index=pd.MultiIndex.from_frame(all_sumstats[group_info_cols].drop_duplicates()))

    # Figure out which columns to use
    p_col = 'p_single' if is_singles else 'p_burden'
    beta_col = 'beta_single' if is_singles else 'beta_burden'
    se_col = 'se_single' if is_singles else 'se_burden'

    # Transform effect sizes, standard errors, and effective sample size into 2D
    # Rows = Unique combinations of info columns
    # Columns = Cohorts
    beta_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=beta_col)
    se_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=se_col)
    n_eff_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='n_eff').mask(np.isnan(beta_2D))
    
    # Weight the Effects by the Inverse of the Variance
    inv_var_2D = 1 / (se_2D ** 2)
    weighted_effects_2D = beta_2D * inv_var_2D

    # Take weighted average of the effects
    meta_results[beta_col + '_inv_var_meta'] = weighted_effects_2D.sum(axis=1) / inv_var_2D.sum(axis=1)
    meta_results[se_col + '_inv_var_meta'] = np.sqrt(1 / inv_var_2D.sum(axis=1))

    # Get Z score and P-Value
    Z = meta_results[beta_col + '_inv_var_meta'] / meta_results[se_col + '_inv_var_meta']
    meta_results.loc[Z.index, p_col + '_inv_var_meta'] = 2 * norm.cdf(-Z.abs())

    # Save number of samples and number of studies
    n_eff_col = 'N_eff_inv_var_meta'
    meta_results[n_eff_col] = n_eff_2D.sum(axis=1).values
    n_studies_col = 'N_studies_inv_var_meta'
    meta_results[n_studies_col] = beta_2D.count(axis=1).values

    return meta_results

def perform_chi_sq_heterogeneity_meta(all_sumstats, group_info_cols, is_singles):
    print('\nDoing Chi-Square Heterogeneity Test')

    # Copy the full summary stats, set up an empty one for results
    all_sumstats = all_sumstats.copy()
    meta_results = pd.DataFrame(dtype=float, index=pd.MultiIndex.from_frame(all_sumstats[group_info_cols].drop_duplicates()))

    # Figure out which columns to use
    p_col = 'p_single' if is_singles else 'p_burden'
    beta_col = 'beta_single' if is_singles else 'beta_burden'
    se_col = 'se_single' if is_singles else 'se_burden'

    # Transform the data into 2D DataFrames for computations
    # Rows = info columns
    # Columns = cohorts
    beta_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=beta_col)
    beta_2D = beta_2D[beta_2D.count(axis=1) > 1]
    se_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=se_col).loc[beta_2D.index]

    # Cochran's Q: inverse-variance weights around the inverse-variance weighted mean effect.
    # (The workbench weighted by sqrt(N_eff), which is not chi-square distributed.)
    weights_2D = (1 / se_2D ** 2).mask(np.isnan(beta_2D))
    weighted_betas_2D = weights_2D * beta_2D

    # Take the weighted average of the effects
    sum_betas = weighted_betas_2D.sum(axis=1)
    sum_weights = weights_2D.sum(axis=1)
    meta_beta = sum_betas / sum_weights
    meta_beta_2D = np.broadcast_to(meta_beta, tuple(reversed(beta_2D.shape))).T

    # Compute the CHI2 test statistic
    deviation = weights_2D * ((beta_2D - meta_beta_2D) ** 2)
    sum_deviation = deviation.sum(axis=1)
    meta_results[p_col + '_chi2_stat'] = sum_deviation.reindex(meta_results.index)

    # Compute the CHI2 P-Value
    # degrees of freedom = number of studies with an effect - 1
    n_studies = beta_2D.count(axis=1)
    chi2_pval = pd.Series(data=chi2.sf(sum_deviation.astype(float), n_studies-1), index=sum_deviation.index)
    meta_results[p_col + '_heterogeneity'] = chi2_pval.reindex(meta_results.index)

    return meta_results

def apply_p_thresholds(all_results, is_singles, p_cols, suggestive_p):
    """
    Calculates three tiers of significance thresholds and adds pass/fail flags.
    Returns a dataframe filtered to rows passing at least one threshold.
    """
    df = all_results.copy()
    if df.empty:
        return df

    # Ensure we can access info columns easily even if they are in index
    df_reset = df.reset_index()
    min_p = df[p_cols].fillna(1).min(axis=1).values

    if is_singles:
        # Singles thresholds: 1. User, 2. Bonferroni(sites), 3. Genome-wide
        unique_sites_count = len(df)
        thresh_unique = 0.05 / unique_sites_count if unique_sites_count > 0 else 0.05
        thresh_genome_wide = 5e-8

        df['threshold_suggestive'] = suggestive_p
        df['threshold_num_variants'] = thresh_unique
        df['threshold_genome_wide'] = thresh_genome_wide

        # Add boolean pass flags
        df['pass_sug'] = min_p <= df['threshold_suggestive']
        df['pass_num_variants'] = min_p <= df['threshold_num_variants']
        df['pass_genome_wide'] = min_p <= df['threshold_genome_wide']

        pass_cols = ['pass_sug', 'pass_num_variants', 'pass_genome_wide']
    else:
        # Regions thresholds: 1. User, 2. Bonferroni(unique genes), 3. Bonferroni(annot), 4. Bonferroni(annot/maf)
        unique_regions_count = df_reset['region'].nunique()
        thresh_unique = 0.05 / unique_regions_count if unique_regions_count > 0 else 0.05

        # Study specific depends on analysis/pheno/maf/annot group
        # Note: Analysis and Pheno are constant for this script execution
        annot_counts = df_reset.groupby(['annot_group'])['region'].nunique()
        group_counts = df_reset.groupby(['annot_group', 'max_maf'])['region'].nunique()

        df['threshold_suggestive'] = suggestive_p
        df['threshold_num_genes'] = thresh_unique
        df['threshold_genes_per_annot'] = [
            0.05 / annot_counts.get(a, 1)
            for a in df_reset['annot_group']
        ]
        df['threshold_genes_per_annot_maf'] = [
            0.05 / group_counts.get((a, m), 1)
            for a, m in zip(df_reset['annot_group'], df_reset['max_maf'])
        ]

        # Add boolean pass flags
        df['pass_sug'] = min_p <= df['threshold_suggestive']
        df['pass_num_genes'] = min_p <= df['threshold_num_genes']
        df['pass_genes_per_annot'] = min_p <= df['threshold_genes_per_annot']
        df['pass_genes_per_annot_maf'] = min_p <= df['threshold_genes_per_annot_maf']

        pass_cols = ['pass_sug', 'pass_num_genes', 'pass_genes_per_annot', 'pass_genes_per_annot_maf']

    # Return rows meeting ANY of the three criteria
    pass_any = df[pass_cols].any(axis=1)

    return df[pass_any]

def aggregate_counts_and_freqs(all_sumstats, group_info_cols, is_singles):
    print('\nAggregating Sample Sizes, MAC and Allele Frequencies')
    meta_results = pd.DataFrame(dtype=float, index=pd.MultiIndex.from_frame(all_sumstats[group_info_cols].drop_duplicates()))

    # Columns to sum (MACs and Sample Sizes)
    mac_cols = ['mac', 'mac_case', 'mac_control', 'n', 'n_case', 'n_control']
    for col in mac_cols:
        if col in all_sumstats.columns:
            mac_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=col)
            meta_results[col + '_meta'] = mac_2D.sum(axis=1, min_count=1)  # NA, not 0, when no cohort has the column

    # Allele Frequency (Weighted Average by Sample Size N)
    af_col = 'af' # This should be mapped from effect_allele_frequency in the munging step
    if af_col in all_sumstats.columns:
        af_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values=af_col)
        n_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='n')
        
        # Weight AF by N of the study
        weighted_af_sum = (af_2D * n_2D).sum(axis=1)
        total_n = n_2D.mask(af_2D.isna()).sum(axis=1)
        meta_results['af_meta'] = weighted_af_sum / total_n

    # Case-specific Allele Frequency (Weighted Average by Case N)
    if 'af_case' in all_sumstats.columns and 'n_case' in all_sumstats.columns:
        af_case_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='af_case')
        n_case_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='n_case')
        weighted_af_case_sum = (af_case_2D * n_case_2D).sum(axis=1)
        total_n_case = n_case_2D.mask(af_case_2D.isna()).sum(axis=1)
        meta_results['af_case_meta'] = weighted_af_case_sum / total_n_case

    # Control-specific Allele Frequency (Weighted Average by Control N)
    if 'af_control' in all_sumstats.columns and 'n_control' in all_sumstats.columns:
        af_control_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='af_control')
        n_control_2D = all_sumstats.pivot(index=group_info_cols, columns='cohort', values='n_control')
        weighted_af_control_sum = (af_control_2D * n_control_2D).sum(axis=1)
        total_n_control = n_control_2D.mask(af_control_2D.isna()).sum(axis=1)
        meta_results['af_control_meta'] = weighted_af_control_sum / total_n_control

    # Impute MAC from AF and N if MAC is missing (common for single-variant inputs)
    if 'af_meta' in meta_results.columns and 'n_meta' in meta_results.columns:
        imputed_mac = 2 * meta_results['af_meta'] * meta_results['n_meta']
        if 'mac_meta' not in meta_results.columns:
            meta_results['mac_meta'] = imputed_mac
        else:
            meta_results['mac_meta'] = meta_results['mac_meta'].fillna(imputed_mac)

    if 'af_case_meta' in meta_results.columns and 'n_case_meta' in meta_results.columns:
        imputed_mac_case = 2 * meta_results['af_case_meta'] * meta_results['n_case_meta']
        if 'mac_case_meta' not in meta_results.columns:
            meta_results['mac_case_meta'] = imputed_mac_case
        else:
            meta_results['mac_case_meta'] = meta_results['mac_case_meta'].fillna(imputed_mac_case)

    if 'af_control_meta' in meta_results.columns and 'n_control_meta' in meta_results.columns:
        imputed_mac_control = 2 * meta_results['af_control_meta'] * meta_results['n_control_meta']
        if 'mac_control_meta' not in meta_results.columns:
            meta_results['mac_control_meta'] = imputed_mac_control
        else:
            meta_results['mac_control_meta'] = meta_results['mac_control_meta'].fillna(imputed_mac_control)

    return meta_results

def read_sumstats(sumstats_list, pheno, info_cols):
    """Read the munged per-cohort files into one long-form table, with 'cohort' and 'ss_filename'.

    A file with a header and no rows (a small cohort with nothing left after munging) is
    skipped: pandas reads its columns as object, and concatenating it would turn every numeric
    column of the combined table into object (the Stouffer test then fails in scipy).
    """
    summary_stats_dfs = []
    for f in sumstats_list:
        print(f)
        temp = pd.read_table(f).drop_duplicates()
        if temp.empty:
            print('  no rows; skipped')
            continue
        name = os.path.basename(f)
        cohort = name.replace('.munged_meta_singles.txt.gz', '').replace('.munged_meta_regions.txt.gz', '').removesuffix(f'.{pheno}')
        temp['cohort'] = cohort
        temp['ss_filename'] = f
        summary_stats_dfs.append(temp)
    if not summary_stats_dfs:
        raise SystemExit(f'No rows in any input file for {pheno}: {", ".join(map(str, sumstats_list))}')
    return pd.concat(summary_stats_dfs)


def main():
    # Parse script arguments
    args = make_arg_parser().parse_args()
    sumstats_list = args.sumstats
    is_singles = args.singles
    analysis = args.analysis
    pheno = args.pheno
    p_thresh = args.pthresh
    out_dir = args.outDir
    output_test_counts_name = args.output_test_counts

    # Set up target output names from the beginning
    output_name = f'{out_dir}{analysis}.{pheno}.meta_{"singles" if is_singles else "regions"}.txt.gz'
    output_filtered_name = f'{out_dir}{analysis}.{pheno}.meta_{"singles" if is_singles else "regions"}.filtered.txt'
    output_N_name = f'{out_dir}{analysis}.{pheno}.meta_{"singles" if is_singles else "regions"}.Ns.txt'
    output_effects_name = f'{out_dir}{analysis}.{pheno}.meta_{"singles" if is_singles else "regions"}.effects.txt.gz'

    # Info columns define unique tests to meta-analyze
    info_cols = ['chr', 'pos', 'effect_allele', 'other_allele'] if is_singles else ['region', 'annot_group', 'max_maf']

    summary_stats = read_sumstats(sumstats_list, pheno, info_cols)

    # Compute Effective sample size for binary phenotypes, keep N for quantitative
    # N_eff = 2 / (1/N_case + 1/N_control); N where case/control counts are missing
    compute_n_eff = 2 / ((1 / summary_stats['n_control']) + (1 / summary_stats['n_case']))
    summary_stats['n_eff'] = compute_n_eff.fillna(summary_stats['n'])

    merge_results = [] # This test will collect results

    # Always perform Stouffer tests on P-values
    stouffer_results = perform_two_tailed_stouffers_meta(summary_stats, info_cols)
    merge_results.append(stouffer_results)

    # Aggregate MAC and AF
    count_results = aggregate_counts_and_freqs(summary_stats, info_cols, is_singles)
    merge_results.append(count_results)

    # If effect sizes are available, do inverse variance weighted and heterogeneity
    if 'beta_single' in summary_stats.columns or 'beta_burden' in summary_stats.columns:
        inv_var_results = perform_inv_var_weighted_meta(summary_stats, info_cols, is_singles)
        merge_results.append(inv_var_results)

        het_chi2_results = perform_chi_sq_heterogeneity_meta(summary_stats, info_cols, is_singles)
        merge_results.append(het_chi2_results)

    # Combine results together
    all_meta_results = pd.concat(merge_results, axis=1)

    # Add variant annotations if provided for single variants
    if is_singles and args.group_files:
        print("\nMapping variant annotations from group files...")

        # Create an ID mapping and set of target variants to minimize memory in the parser
        if 'variant_id' in summary_stats.columns:
            # Use unique cohort records to map results index back to the original variant IDs
            id_map = summary_stats.drop_duplicates(subset=info_cols).set_index(info_cols)['variant_id'].to_dict()
        else:
            # Construct standard SAIGE format ID: chr<CHR>_<POS>_<REF>_<ALT>
            id_map = {idx: f"chr{idx[0]}_{idx[1]}_{idx[3]}_{idx[2]}" for idx in all_meta_results.index}

        target_vars = set(id_map.values())
        variant_annotations = parse_group_files(args.group_files, target_vars)

        # Assign annotations to results using the ID map
        all_meta_results['annotation'] = [variant_annotations.get(id_map.get(idx), 'NA') for idx in all_meta_results.index]

    # Apply MAC Filtering (includes imputed MACs from singles)
    if 'mac_meta' in all_meta_results.columns:
        start_len = len(all_meta_results)
        all_meta_results = all_meta_results[all_meta_results['mac_meta'].fillna(0) >= args.min_mac]
        print(f'Filtered {start_len - len(all_meta_results)} tests with MAC < {args.min_mac}')
    if 'mac_case_meta' in all_meta_results.columns and 'mac_control_meta' in all_meta_results.columns:
        start_len = len(all_meta_results)
        all_meta_results = all_meta_results[
            (all_meta_results['mac_case_meta'].fillna(0) >= args.min_cc_mac) &
            (all_meta_results['mac_control_meta'].fillna(0) >= args.min_cc_mac)
        ]
        print(f'Filtered {start_len - len(all_meta_results)} tests with case/control MAC < {args.min_cc_mac}')

    # Finalizing full results columns and sorting BEFORE filtering
    # so that filtered results inherit the metadata
    all_meta_results.insert(0, 'analysis', analysis)
    all_meta_results.insert(1, 'phenotype', pheno)

    # Insert the gene region information if needed,
    # sort results by genomic position
    if not is_singles:
        gene_file = pd.read_table(args.geneFile, sep=r'\s+', index_col='gene_id')
        gene_file = gene_file[~gene_file.index.duplicated()]
        gene_id_order = all_meta_results.index.get_level_values('region')
        all_meta_results.insert(0, 'chr', gene_file.reindex(gene_id_order)['chromosome'].values)
        all_meta_results.insert(1, 'pos_start', gene_file.reindex(gene_id_order)['seq_region_start'].values)
        all_meta_results.insert(2, 'pos_stop', gene_file.reindex(gene_id_order)['seq_region_end'].values)
        all_meta_results.insert(3, 'gene_symbol', gene_file.reindex(gene_id_order)['gene_symbol'].values)

        all_meta_results = all_meta_results.sort_values(by=['chr', 'pos_start', 'annot_group', 'max_maf'])
    else:
        all_meta_results = all_meta_results.sort_values(by=['chr', 'pos'])

    # Identify P-value columns for significance checking
    p_cols = [c for c in all_meta_results.columns if 'p_' in c and 'chi' not in c and 'heterogeneity' not in c]
    n_study_cols = [c for c in all_meta_results.columns if 'N_studies' in c]

    # Calculate Thresholds and apply Filter
    filtered_out = apply_p_thresholds(all_meta_results, is_singles, p_cols, args.pthresh)

    # Reorder columns to put thresholds and pass flags at the end
    if not filtered_out.empty:
        thresh_cols = [c for c in filtered_out.columns if 'threshold' in c or 'pass_' in c]
        cols = [c for c in filtered_out.columns if c not in thresh_cols] + thresh_cols
        filtered_out = filtered_out[cols]
        # Sort by significance
        p_sort_col = [c for c in p_cols if c in filtered_out.columns][0]
        filtered_out = filtered_out.sort_values(by=p_sort_col)

    # Write full output
    all_meta_results.to_csv(output_name, sep='\t', na_rep='NA', compression=GZIP)

    filtered_out.to_csv(output_filtered_name, sep='\t', na_rep='NA')

    # Get max sample sizes for all cohort/phenotype tests
    N_df = pd.Series(index=['PHENO', 'ANALYSIS', 'N_Samples', 'N_Cases', 'N_Controls'], dtype=object)
    N_df['PHENO'] = pheno
    N_df['ANALYSIS'] = analysis

    n_cols = [c for c in all_meta_results.columns if 'N_eff' in c]
    max_meta_N = all_meta_results[n_cols].max().max()
    N_df['N_Samples'] = max_meta_N

    if 'n_case_meta' in all_meta_results.columns:
        N_df['N_Cases'] = all_meta_results['n_case_meta'].max()
    if 'n_control_meta' in all_meta_results.columns:
        N_df['N_Controls'] = all_meta_results['n_control_meta'].max()

    N_df.index.name = 'col_name'
    N_df.name = 'value'
    N_df.to_csv(output_N_name, sep='\t')

    # Save number of tests performed
    if is_singles:
        test_counts_df = pd.DataFrame({
            'analysis': [analysis],
            'phenotype': [pheno],
            'annot_group': ['singles'],
            'max_maf': ['singles'],
            'count': [len(all_meta_results)]
        })
    else: # Regions
        # Group by analysis, phenotype, annot_group, max_maf and count
        test_counts_df = all_meta_results.groupby(['analysis', 'phenotype', 'annot_group', 'max_maf']).size().reset_index(name='count')

    test_counts_df.to_csv(output_test_counts_name, sep='\t', index=False)

    # Keep a record of the individual study statistics used for each test
    save_cols = ['p_single', 'beta_single', 'se_single', 'p_burden', 'beta_burden', 'se_burden', 'p_skat', 'p_skato']
    save_cols = [c for c in save_cols if c in summary_stats.columns]

    save_dfs = []
    for col_name in save_cols:
        col_2D = summary_stats.pivot(index=info_cols, columns='cohort', values=col_name)
        col_2D.columns = [f'{col_name}_{c}' for c in col_2D.columns]
        save_dfs.append(col_2D)

    save_df = pd.concat(save_dfs, axis=1)
    save_df.index.names = info_cols

    save_df.to_csv(output_effects_name, sep='\t', na_rep='NA', compression=GZIP)


if __name__ == '__main__':
    main()
