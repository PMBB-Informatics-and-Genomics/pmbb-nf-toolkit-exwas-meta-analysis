# Build context is docker/ only. Never COPY pipeline code here: Nextflow stages bin/ itself.
# Image: pennbiobank/exwas-meta-analysis:<version>. Build: docker build -t pennbiobank/exwas-meta-analysis:0.0.0 docker/
FROM mambaorg/micromamba:1.5.10
COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && micromamba clean -afy
# The env must be on PATH in the image itself: Singularity/Apptainer skips the micromamba
# entrypoint that activates it under Docker (CONVENTIONS.md, Image rule).
ENV PATH=/opt/conda/bin:$PATH
# Smoke test, last. Exec form skips micromamba's activating SHELL, so this runs the way
# Singularity does; CI runs it again without the entrypoint, as a non-root user.
COPY smoke.sh /usr/local/bin/nftk-smoke
RUN ["/bin/sh", "/usr/local/bin/nftk-smoke"]
