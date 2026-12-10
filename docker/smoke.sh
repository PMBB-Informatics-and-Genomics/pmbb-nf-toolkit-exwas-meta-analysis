#!/bin/sh
# Image smoke test (CONVENTIONS.md, Image rule). Runs at build time and again in CI without the
# entrypoint, as a non-root user, the way Singularity runs tasks. Lists every tool the
# pipeline calls and imports every Python package bin/ uses.
set -eu
command -v bash >/dev/null   # Nextflow runs every task with bash
ps --version >/dev/null      # Nextflow task metrics
python --version
python3 -c "import argparse, gzip, json, numpy, pandas, scipy.stats; print('numpy', numpy.__version__, 'pandas', pandas.__version__, 'scipy', scipy.__version__)"
echo "smoke ok"
