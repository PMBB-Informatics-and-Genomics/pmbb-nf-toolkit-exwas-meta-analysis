#!/usr/bin/env python3
"""Build the simulated SAIGE ExWAS summary statistics in tests/data/sumstats/.

Port of the workbench's Test_Data/simulate_exwas_sumstats.py (dataset SYN_EXWAS_SUMSTATS),
repointed from PMBB-hosted HapMap3 / Ensembl 111 files to public test-data release assets:
genes and variants come from `syn-saige-group-files-v1` (147 Ensembl 113 protein-coding genes
of the region panel and their chrN:pos:ref:alt variants), so

  * every region name is in `ref-ensembl-gene-coords-v1` ensembl113_grch38_panel.genes.tsv
    (the tests' gene_location_file), and
  * every single-variant ID is in the syn_saige_group.chr*.txt group files (the tests'
    group_file_prefixes), so the joint group-file annotation path is exercised.

Columns and file names match pmbb-nf-toolkit-saige-family exwas output
(<cohort>/Sumstats/<cohort>.<pheno>.exwas_{regions,singles}.saige.gz). Values are simulated:
null effects everywhere except planted signals in PCSK9 (pLoF/missense masks and the
stop_gained variant chr1:55063542:C:A) and APOE missense. POP3 has no quant_PHENO1 regions
file (tests the sumstats_dropped.txt log) and POP2/POP3 miss some rows (tests unequal coverage).

Usage (from the repo root; needs numpy, pandas, scipy as in requirements.txt):
  python3 tests/data/make_fixture.py [--genes PATH --variants PATH] [--out tests/data/sumstats]
Without --genes/--variants the two assets are downloaded and checked against pinned sha256s.
Reruns are byte-identical with the pinned numpy/pandas.
"""
import argparse
import hashlib
import shutil
import tempfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

RELEASE = 'https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data/releases/download/syn-saige-group-files-v1'
ASSETS = {
    'genes': ('syn_saige_group.genes.tsv', 'c4d4fc6f6112c00893067c16c2d38c340ee68a1f59efe73896b8bff3a2e89679'),
    'variants': ('syn_saige_group.variants.tsv', '2a45a16d135b85bfae5aab98c6706fac42f4c1fa6ac5361cb7d7e0fec7154f57'),
}
SEED = 314159
COHORTS = {'POP1': 6000, 'POP2': 4000, 'POP3': 2500}  # sample sizes
PHENOS = {'bin_PHENO1': 0.2, 'quant_PHENO1': None}    # case prevalence (None = quantitative)
MAX_MAFS = [0.0001, 0.001, 0.01]
PCSK9, APOE = 'ENSG00000169174', 'ENSG00000130203'
PCSK9_PLOF = 'chr1:55063542:C:A'
GZIP = {'method': 'gzip', 'mtime': 0}


def fetch(key, path):
    name, sha = ASSETS[key]
    if path is None:
        tmp = Path(tempfile.mkdtemp()) / name
        with urllib.request.urlopen(f'{RELEASE}/{name}') as r, open(tmp, 'wb') as out:
            shutil.copyfileobj(r, out)
        path = tmp
    digest = hashlib.sha256(Path(path).read_bytes()).hexdigest()
    if digest != sha:
        raise SystemExit(f'{path}: sha256 {digest} != pinned {sha}')
    return pd.read_table(path)


def region_tests(genes):
    """One row per (gene, mask, max_maf) that has variants in the mask."""
    rows = []
    for g in genes.itertuples():
        masks = []
        if g.n_pLoF:
            masks.append('pLoF')
        if g.n_missense:
            masks.append('missense')
        if g.n_synonymous:
            masks.append('synonymous')
        if g.n_pLoF + g.n_missense:
            masks.append('pLoF;missense')
        n_var = {'pLoF': g.n_pLoF, 'missense': g.n_missense, 'synonymous': g.n_synonymous,
                 'pLoF;missense': g.n_pLoF + g.n_missense}
        for m in masks:
            for maf in MAX_MAFS:
                rows.append((g.gene_id, m, maf, n_var[m]))
    return pd.DataFrame(rows, columns=['gene', 'annot', 'max_maf', 'n_var'])


def true_effect(gene, annot):
    if gene == PCSK9 and annot in ('pLoF', 'pLoF;missense'):
        return 0.6
    if gene == PCSK9 and annot == 'missense':
        return 0.3
    if gene == APOE and annot in ('missense', 'pLoF;missense'):
        return 0.4
    return 0.0


def simulate_regions(tests, n, prev, rng):
    df = tests.copy()
    # aggregate MAC grows with the MAF cutoff and the number of variants in the mask
    mac = np.maximum(1, np.round(2 * n * df['max_maf'] * np.sqrt(df['n_var']) * rng.uniform(0.3, 1.0, len(df))))
    df['mac'] = mac.astype(int)
    scale = 1.0 if prev is None else 1 / np.sqrt(prev * (1 - prev))
    se = scale / np.sqrt(df['mac'])
    # planted effects are in trait SD units, so binary traits get the same power as quantitative ones
    beta = scale * np.array([true_effect(g, a) for g, a in zip(df['gene'], df['annot'])])
    df['beta_burden'] = rng.normal(beta, se)
    df['se_burden'] = se
    z = df['beta_burden'] / se
    df['p_value_burden'] = 2 * norm.sf(np.abs(z))
    df['p_value_skat'] = 2 * norm.sf(np.abs(z + rng.normal(0, 1, len(df))) / np.sqrt(2))  # correlated with burden, uniform under the null
    df['p_value'] = np.minimum(1.0, 1.5 * np.minimum(df['p_value_burden'], df['p_value_skat']))  # SKAT-O stand-in
    df['rare_var_count'] = df['n_var']
    df['ultrarare_var_count'] = rng.integers(0, df['n_var'] + 1)
    if prev is not None:
        n_case = int(round(prev * n))
        df['mac_case'] = np.round(df['mac'] * rng.uniform(0.1, 0.4, len(df))).astype(int)
        df['mac_control'] = df['mac'] - df['mac_case']
        df['N_case'] = n_case
        df['N_ctrl'] = n - n_case
    df['N'] = n
    cols = ['gene', 'annot', 'max_maf', 'p_value', 'p_value_burden', 'p_value_skat', 'beta_burden', 'se_burden',
            'mac', 'mac_case', 'mac_control', 'rare_var_count', 'ultrarare_var_count', 'N_case', 'N_ctrl', 'N']
    return df[[c for c in cols if c in df.columns]]


def simulate_singles(variants, n, prev, rng):
    df = variants.copy()
    ref_alt = df['variant_id'].str.split(':', expand=True)
    df['chromosome'] = df['chrom']
    df['base_pair_location'] = df['pos']
    df['other_allele'] = ref_alt[2]
    df['effect_allele'] = ref_alt[3]
    af = np.exp(rng.uniform(np.log(2e-4), np.log(0.05), len(df)))
    df['effect_allele_count'] = np.maximum(1, np.round(2 * n * af)).astype(int)
    df['effect_allele_frequency'] = df['effect_allele_count'] / (2 * n)
    scale = 1.0 if prev is None else 1 / np.sqrt(prev * (1 - prev))
    se = scale / np.sqrt(2 * n * df['effect_allele_frequency'] * (1 - df['effect_allele_frequency']))
    beta = scale * np.where(df['variant_id'] == PCSK9_PLOF, 1.0, 0.0)
    df['beta'] = rng.normal(beta, se)
    df['standard_error'] = se
    df['p_value'] = 2 * norm.sf(np.abs(df['beta'] / se))
    if prev is not None:
        n_case = int(round(prev * n))
        df['n_case'] = n_case
        df['n_ctrl'] = n - n_case
    df['n'] = n
    cols = ['chromosome', 'base_pair_location', 'variant_id', 'other_allele', 'effect_allele', 'effect_allele_count',
            'effect_allele_frequency', 'beta', 'standard_error', 'p_value', 'n_case', 'n_ctrl', 'n']
    return df[[c for c in cols if c in df.columns]]


def drop_rows(df, frac, rng, keep_ids, id_col):
    """Drop a random fraction of rows, never the planted-signal rows."""
    drop = (rng.uniform(size=len(df)) < frac) & ~df[id_col].isin(keep_ids)
    return df[~drop]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genes', help='local syn_saige_group.genes.tsv (default: download)')
    ap.add_argument('--variants', help='local syn_saige_group.variants.tsv (default: download)')
    ap.add_argument('--out', default=str(Path(__file__).parent / 'sumstats'))
    args = ap.parse_args()

    genes = fetch('genes', args.genes).sort_values(['chrom', 'start', 'gene_id'])
    variants = fetch('variants', args.variants).drop_duplicates('variant_id').sort_values(['chrom', 'pos', 'variant_id'])
    tests = region_tests(genes)

    out = Path(args.out)
    if out.exists():
        shutil.rmtree(out)
    rng = np.random.default_rng(SEED)
    for cohort, n in COHORTS.items():
        d = out / cohort / 'Sumstats'
        d.mkdir(parents=True)
        for pheno, prev in PHENOS.items():
            regions = simulate_regions(tests, n, prev, rng)
            singles = simulate_singles(variants, n, prev, rng)
            if cohort != 'POP1':
                frac = 0.1 if cohort == 'POP2' else 0.2
                regions = drop_rows(regions, frac, rng, [PCSK9, APOE], 'gene')
                singles = drop_rows(singles, frac, rng, [PCSK9_PLOF], 'variant_id')
            if not (cohort == 'POP3' and pheno == 'quant_PHENO1'):
                regions.to_csv(d / f'{cohort}.{pheno}.exwas_regions.saige.gz', sep='\t', index=False, compression=GZIP)
            singles.to_csv(d / f'{cohort}.{pheno}.exwas_singles.saige.gz', sep='\t', index=False, compression=GZIP)
            print(f'{cohort} {pheno}: {len(regions)} region tests, {len(singles)} variants')


if __name__ == '__main__':
    main()
