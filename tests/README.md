# Tests

| Layer | Command | Runs in CI |
|---|---|---|
| Unit tests for `bin/` (pytest, 14 tests) | `python -m pytest` | every PR (`pytest: true`) |
| Pipeline tests, `core` tag (sumstats_dir layout with regions + singles + joint group files; sample sheet with SKAT/SKAT-O only and MAC filters) | `nf-test test --tag core` | every PR |
| Pipeline test, untagged = extended (missing `--analyses` fails before any task) | `nf-test test` | by hand / `extended-tests` label |
| Stub run | `nextflow run . -profile test -stub-run --outdir /tmp/stub` | every PR |

Checks shared by the nf-tests are in `lib/MetaChecks.groovy`. The snapshot (`main.nf.test.snap`) holds the integer tables (sizes, test counts), the merged group files and the row identities of the top-hit tables, not float digits.

## Test data feasibility (OVERHAUL_PLAN §7a)

| Item | Value |
|---|---|
| Dataset | `SYN_EXWAS_SUMSTATS` (rebuilt): `tests/data/sumstats/<POP1-3>/Sumstats/<cohort>.{bin,quant}_PHENO1.exwas_{regions,singles}.saige.gz`, SAIGE ExWAS columns as pmbb-nf-toolkit-saige-family writes them. Built by `tests/data/make_fixture.py` (seed 314159) on the genes and variants of `SYN_SAIGE_GROUP_FILES` (147 Ensembl 113 protein-coding genes of the region panel), with planted PCSK9 and APOE signals. POP3 has no `quant_PHENO1` regions file (exercises `sumstats_dropped.txt`). `tests/data/samplesheet.csv` points at the same files under biobank-style cohort names. Reused by URL, not copied: `REF_ENSEMBL_GENE_COORDS` (`ref-ensembl-gene-coords-v1/ensembl113_grch38_panel.genes.tsv`, `gene_location_file`) and `SYN_SAIGE_GROUP_FILES` (`syn-saige-group-files-v1/syn_saige_group.chr*.txt`, `group_file_prefixes`) from pmbb-nf-toolkit-test-data releases |
| Source and licence | Simulated values only; gene and variant IDs from the public test-data assets (1000 Genomes-derived panel variants, Ensembl gene models). No PMBB-derived data. The workbench fixture (`ExWAS_Meta_Analysis/test_data/`, HapMap3 positions from a PMBB-hosted file and Ensembl 111 gene IDs) is not used. MIT, like the repo |
| Size | about 590 KB in the repo; the two release assets read by URL are under 1 MB |
| CI runtime | `core` nf-tests about 40 s locally (Docker, 2 tests); pytest about 2 s; stub run about 15 s |
| §7a option used | Synthetic, in the pipeline repo (this pipeline only, far under 50 MB); shared references reused from pmbb-nf-toolkit-test-data release assets |

Rebuild the sumstats (byte-identical with the pinned numpy/pandas, so run it in the image):

```bash
docker run --rm --entrypoint "" --user $(id -u):$(id -g) -e HOME=/tmp -v $PWD:/repo -w /repo \
  pennbiobank/exwas-meta-analysis:0.0.0 python3 -I tests/data/make_fixture.py
```

Without `--genes` / `--variants` the script downloads the two `syn-saige-group-files-v1` tables and checks their sha256.
