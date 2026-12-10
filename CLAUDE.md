# pmbb-nf-toolkit-exwas-meta-analysis

## Contract
- Every process: one resource label (process_single|low|medium|high|long|high_memory) and a `stub:` block.
- Params: every param is in nextflow_schema.json with type + description. Output directory is `outdir`.
- No absolute paths, queue names, hostnames or PMBB identifiers. Site config lives in pmbb-nf-toolkit-site.
- Docker build context is docker/ only. Never COPY pipeline code into the image.
- Image works under Singularity: tools on the image's ENV PATH (no entrypoint/activation), `procps` installed, and `docker/smoke.sh` checks every tool and package (CONVENTIONS.md, Image rule).
- manifest.version and process.container carry `// x-release-please-version`. Never edit versions by hand.

## Commands
- Stub: `nextflow run . -profile test -stub-run --outdir /tmp/stub`
- Tests: `nf-test test --tag core` (all: `nf-test test`)
- README tables: `python3 <actions>/actions/readme-tables/schema_to_md.py`
- Scrub: `pre-commit run --all-files`

## PRs
- Title is a Conventional Commit; use `!` for anything VERSIONING.md calls MAJOR.
- Update README prose in the same PR as behaviour/param changes.

## Pipeline notes
- Ported from geno_pheno_workbench `ExWAS_Meta_Analysis/` (no history). Plots and Biofilter were off there and are not ported.
- `--analyses` is a map. Nextflow merges a params-file map into one set in a config (the `test` profile sets one), so tests drop profile analyses by setting them to null; `analyses()` in main.nf skips null entries.
- Column defaults match pmbb-nf-toolkit-saige-family exwas output. `munge_sumstats_for_exwas_meta.py` drops unmapped raw test columns (`p_value*`, `beta*`, `se_*`, `standard_error*`) so only mapped columns become test inputs.
- Heterogeneity is Cochran's Q (1/se² weights); the workbench used sqrt(N_eff) weights. Keep it a true chi-square.
- Test data: `tests/data/make_fixture.py` (see tests/README.md); rerun it in the image so output is byte-identical. Top-hit CSVs quote the singles `annotation` field (it holds commas); `tests/lib/MetaChecks.groovy` parses quotes.
- Unit tests: `python -m pytest` (tests/python, loads bin/ scripts as modules).
