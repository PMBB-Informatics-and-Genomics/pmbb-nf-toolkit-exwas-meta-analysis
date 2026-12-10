# ExWAS meta-analysis

[![CI](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis)](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis/releases)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25071946.svg)](https://doi.org/10.5281/zenodo.25071946)

## Overview

A Nextflow DSL2 pipeline that meta-analyzes exome-wide association (ExWAS) summary statistics from SAIGE across cohorts or biobanks. It handles both gene-based region tests (burden, SKAT, SKAT-O per gene, mask and MAF cutoff) and rare single-variant tests. For each meta-analysis you define (a name and its list of cohorts) and each phenotype it computes:

- a sample-size weighted **Stouffer** p-value for every p-value column given (burden, SKAT, SKAT-O, single variant);
- an **inverse-variance weighted** effect, standard error and p-value where effect sizes are given (burden and single variant);
- **Cochran's Q** heterogeneity (chi-square) for those effects;
- summed minor allele counts and sample sizes, with optional MAC filters;
- top-hit tables with suggestive and Bonferroni-style thresholds, gene coordinates and symbols for region tests, and gene/mask annotation for single variants from SAIGE group files.

Toolkit category: meta-analysis. It reads the ExWAS output of [pmbb-nf-toolkit-saige-family](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-saige-family) as is.

## Quick start

```bash
nextflow run PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis -r vX.Y.Z -profile docker -params-file params.yaml
```

`params.yaml`:

```yaml
sumstats_dir: /path/to/saige_exwas_results     # <dir>/<cohort>/Sumstats/<cohort>.<pheno>.exwas_{regions,singles}.saige.gz
analyses:
  AFR_EUR: [AFR_ALL, EUR_ALL]
  ALL: [AFR_ALL, EUR_ALL, EAS_ALL]
bin_pheno_list: [T2D]
quant_pheno_list: [LDL_median]
gene_location_file: /path/to/ensembl_gene_locations.tsv
outdir: results
```

`analyses` is a map, so give it in a params file rather than on the command line.

## Installation

- [Nextflow](https://www.nextflow.io/) >= 24.04.3
- Docker or Singularity/Apptainer. The container image is `pennbiobank/exwas-meta-analysis:<version>`; the version matches the pipeline release tag.

## Inputs

- **Summary statistics**, one file per cohort x phenotype x test type, tab-separated, gzipped or not. Give them in one of two ways:
  - `--sumstats_dir`: a folder laid out as `<sumstats_dir>/<cohort>/Sumstats/<cohort>.<pheno><suffix>`, the layout pmbb-nf-toolkit-saige-family writes. The suffixes are `--regions_sumstats_suffix` and `--singles_sumstats_suffix`.
  - `--input`: a sample sheet CSV with columns `cohort`, `phenotype`, `type` (`regions` or `singles`) and `sumstats` (a path or URL; relative paths resolve against the sample sheet's folder). Use it to combine results that live in different places, for example two biobanks.

  An expected file that is missing (or a region file of 100 bytes or less, which holds only a header) is left out and listed in `ExWAS_Meta/sumstats_dropped.txt`; the analysis runs on the cohorts that remain.
- **Column names**: the `*_cols` params map the meta-analysis's internal names to your columns. The defaults match SAIGE ExWAS output from pmbb-nf-toolkit-saige-family (GWAS-SSF style names for single variants). Set `burden_cols`, `skat_p_col`, `skato_p_col` or `singles_effect_cols` to null to skip that test. SAIGE's own `p_value` column in region output is the SKAT-O p-value: set `skato_p_col: p_value` to meta-analyze it.
- **Gene locations** (`--gene_location_file`, required for region tests): whitespace-separated, with columns `gene_id`, `chromosome`, `seq_region_start`, `seq_region_end`, `gene_symbol` (an Ensembl BioMart export). Region names in the sumstats must be the `gene_id`s.
- **SAIGE group files** (optional, `--group_file_prefixes` with `--group_file_chromosomes`): files `<prefix><chr>.txt`, one prefix per cohort or biobank. They are merged per chromosome and used to annotate each meta-analyzed single variant with its genes and masks.

Summary statistics follow the [summary statistics](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/sumstats.md) conventions of I/O standard v0 where SAIGE does.

## Parameters

<!-- params:start -->
### Inputs

Where the per-cohort summary statistics are and which analyses to run. Give exactly one of sumstats_dir and input.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--sumstats_dir` | string |  |  | Folder laid out as <sumstats_dir>/<cohort>/Sumstats/<cohort>.<phenotype><suffix> (the pmbb-nf-toolkit-saige-family exwas output folder, or symlinks in that shape). |
| `--input` | string |  |  | Sample sheet CSV with columns cohort, phenotype, type (regions or singles) and sumstats (path or URL; relative paths resolve against the sample sheet's folder). Use it instead of sumstats_dir to combine results from several biobanks or folders. |
| `--analyses` | object |  | yes | Map of meta-analysis name to the cohorts it combines, e.g. {ALL: [AFR, EUR], EUR_only: [EUR]}. Cohort names match the sumstats_dir folders or the sample sheet's cohort column. An analysis set to null is skipped (Nextflow merges this map from a params file into one set in a config, so null drops an analysis a profile defines). |
| `--bin_pheno_list` | ['array', 'string'] | `[]` |  | Binary phenotypes to meta-analyze (a list, or comma-separated). |
| `--quant_pheno_list` | ['array', 'string'] | `[]` |  | Quantitative phenotypes to meta-analyze (a list, or comma-separated). |
| `--regions_sumstats_suffix` | string | `.exwas_regions.saige.gz` |  | File name suffix of the gene-based (region) sumstats in the sumstats_dir layout. |
| `--singles_sumstats_suffix` | string | `.exwas_singles.saige.gz` |  | File name suffix of the single-variant sumstats in the sumstats_dir layout. |
| `--gene_location_file` | string |  |  | Gene coordinates, whitespace-separated with columns gene_id, chromosome, seq_region_start, seq_region_end, gene_symbol (Ensembl BioMart layout). Region names must be gene_ids. Required for region tests. |
| `--group_file_prefixes` | ['array', 'string'] | `[]` |  | Optional SAIGE group file prefixes (one per cohort or biobank); files are <prefix><chr>.txt. They are merged per chromosome and used to annotate meta-analyzed single variants with their genes and masks. |
| `--group_file_chromosomes` | ['array', 'string'] | `[]` |  | Chromosomes to read group files for, with group_file_prefixes. A chromosome with no file for a prefix is skipped. |

### Column names

Map the internal column names (keys) to the columns of the input sumstats (values). Defaults match pmbb-nf-toolkit-saige-family exwas output. Columns that are not mapped are kept as they are, so SAIGE's mac, mac_case, mac_control and variant_id are used without mapping; unmapped test columns (p_value*, beta*, se_*, standard_error*) are dropped, so only mapped columns feed the tests.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--regions_info_cols` | object | `{"region": "gene", "annot_group": "annot", "max_maf": "max_maf", "n": "N", "n_case": "N_case", "n_control": "N_ctrl"}` |  | Region test identity and sample-size columns. region, annot_group and max_maf are required; n, n_case and n_control set the Stouffer weights. |
| `--burden_cols` | ['object', 'null'] | `{"beta": "beta_burden", "se": "se_burden", "p_value": "p_value_burden"}` |  | Burden effect, standard error and p-value columns (keys beta, se, p_value). Set to null to skip the burden meta-analysis. |
| `--skat_p_col` | ['string', 'null'] | `p_value_skat` |  | SKAT p-value column; null to skip. |
| `--skato_p_col` | ['string', 'null'] |  |  | SKAT-O p-value column (SAIGE's p_value); null (default) to skip. |
| `--singles_info_cols` | object | `{"chr": "chromosome", "pos": "base_pair_location", "effect_allele": "effect_allele", "other_allele": "other_allele", "n": "n", "n_case": "n_case", "n_control": "n_ctrl"}` |  | Single-variant identity and sample-size columns. chr, pos, effect_allele and other_allele are required. |
| `--singles_effect_cols` | ['object', 'null'] | `{"beta": "beta", "se": "standard_error", "p_value": "p_value"}` |  | Single-variant effect, standard error and p-value columns (keys beta, se, p_value). Set to null to skip the single-variant meta-analysis. |

### Filters and output

Test filters, top-hits threshold and where results go.

| Parameter | Type | Default | Required | Description |
|---|---|---|---|---|
| `--min_mac` | number | `0` |  | Drop meta-analyzed tests whose summed minor allele count (mac, or 2 x AF x N for single variants) is below this. |
| `--min_cc_mac` | number | `0` |  | Binary traits: drop tests whose summed case or control MAC is below this. |
| `--p_cutoff_summarize` | number | `1e-05` |  | Suggestive p-value threshold for the top-hits tables (Bonferroni thresholds are added as columns). |
| `--outdir` | string | `results` |  | Output directory. |
<!-- params:end -->

## Outputs

Under `--outdir` (full list with columns: [docs/outputs.json](docs/outputs.json)):

| Path | Format | Contents |
|---|---|---|
| `Summary/exwas_regions_meta_all_suggestive.csv` | csv | Region top hits over all analyses and phenotypes: Stouffer, inverse-variance and heterogeneity results, gene coordinates and symbol, thresholds and `pass_*` flags |
| `Summary/exwas_singles_meta_all_suggestive.csv` | csv | Single-variant top hits, with the group-file `annotation` (`(gene:mask,...)`) |
| `Summary/exwas_meta_analysis_sizes.csv` | csv | Effective N, cases and controls per analysis, phenotype and test type |
| `Summary/exwas_meta_test_counts.csv` | csv | Number of tests per analysis, phenotype, mask and MAF cutoff |
| `Summary/exwas_meta_params.json` | json | The params of the run |
| `ExWAS_Meta/Sumstats/<analysis>.<pheno>.meta_{regions,singles}.txt.gz` | tsv | Full meta-analysis results |
| `ExWAS_Meta/Sumstats/<analysis>.<pheno>.meta_{regions,singles}.filtered.txt` | tsv | Rows passing any threshold |
| `ExWAS_Meta/Sumstats/<analysis>.<pheno>.meta_{regions,singles}.effects.txt.gz` | tsv | Per-cohort p-values, effects and standard errors side by side |
| `ExWAS_Meta/Sumstats/<analysis>.<pheno>.meta_{regions,singles}.{Ns,test_counts}.txt` | tsv | Per-analysis sizes and test counts |
| `ExWAS_Meta/Input_Munged/<cohort>.<pheno>.munged_meta_{regions,singles}.txt.gz` | tsv | Each input renamed to the internal column names |
| `ExWAS_Meta/Joint_Group_Files/joint_group_files.chr<chr>.txt` | txt | Merged SAIGE group files (with `--group_file_prefixes`) |
| `ExWAS_Meta/sumstats_dropped.txt` | txt | Expected inputs that were missing or empty |

Thresholds: `threshold_suggestive` is `--p_cutoff_summarize`. For regions, `threshold_num_genes` is 0.05 over the number of genes, and the `genes_per_annot(_maf)` thresholds divide by genes per mask (and MAF cutoff). For single variants, `threshold_num_variants` is 0.05 over the number of variants and `threshold_genome_wide` is 5e-8.

Every run also writes `manifest.json` to the output directory. It records the pipeline name and version, the I/O standard version, the start time, the parameters used and a list of the output files. Its format is defined by [`manifest.schema.json`](https://github.com/PMBB-Informatics-and-Genomics/pmbb-geno-pheno-toolkit/blob/main/standards/v0/manifest.schema.json).

## Profiles and platforms

- `docker`, `singularity`: container engines. Use one of them.
- `slurm`, `lsf`: generic executors with no queue names; add site settings with `-c your_site.config`.
- `test`: the bundled test data (needs internet access for two public reference files).

Tested on: local Docker (`platforms_tested` in [toolkit.yml](toolkit.yml)).

## Testing

```bash
nextflow run . -profile test,docker --outdir results-test   # end to end on the bundled data
nextflow run . -profile test -stub-run --outdir /tmp/stub    # wiring only
nf-test test --tag core                                       # what CI runs on every PR
python -m pytest                                              # unit tests for bin/
```

The test data are simulated SAIGE ExWAS summary statistics for three cohorts in `tests/data/sumstats/` (built by `tests/data/make_fixture.py`), plus gene coordinates and SAIGE group files from the public [pmbb-nf-toolkit-test-data](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-test-data) releases. See [tests/README.md](tests/README.md).

## Upgrading

From the legacy `pmbb-nf-toolkit-exwas-meta-analysis` (versions before v1.0.0, now archived as `pmbb-nf-toolkit-exwas-meta-analysis-legacy`):

- This repository replaced the legacy one under the same name at v1.0.0. Nextflow keeps the old history in its cache, so run `nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis` once before `nextflow run ... -r v1.0.0`.
- If you ran `nextflow pull` before dropping, the pull fails and leaves merge conflicts in Nextflow's copy; after that every command, `nextflow drop` included, stops with "Project config file is malformed". Delete the copy and run again: `rm -rf ~/.nextflow/assets/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis` (or under `$NXF_HOME/assets/` if you set it).
- Pin a release with `-r vX.Y.Z`. The legacy tags remain in `pmbb-nf-toolkit-exwas-meta-analysis-legacy`.

Changes from the workbench version (`ExWAS_Meta_Analysis/` in geno_pheno_workbench):

- Outputs go under `--outdir` (default `results`), not the launch directory, and sumstats are read from `--sumstats_dir` or `--input` instead of the launch directory.
- `my_python`, `region_plot_pcol` and the Biofilter params are gone (plots and Biofilter annotation were already switched off).
- The heterogeneity test is now Cochran's Q with inverse-variance weights. The workbench weighted by the square root of the effective N, so its `*_chi2_stat` and `*_heterogeneity` values were not chi-square distributed and were far too small under the null.

If this pipeline was moved to a new repository or reset (a "swap") and you previously pulled it with Nextflow, the cached copy may be stale. Clear it before running again:

```bash
nextflow drop PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis
```

## Citation

There is no DOI yet. Cite the repository URL and the release tag you used; see [CITATION.cff](CITATION.cff).

## Changelog

See [CHANGELOG.md](CHANGELOG.md) and the [GitHub releases](https://github.com/PMBB-Informatics-and-Genomics/pmbb-nf-toolkit-exwas-meta-analysis/releases).
