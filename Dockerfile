# syntax=docker/dockerfile:1
# PlantOmicsGWAS container image
#
# Same tools as environment.yml; the package is installed from this source
# tree (environment-dev.yml), so the image matches the commit it is built from.
#
#   docker build -t plantomicsgwas:1.3.0 .
#   docker run --rm -v "$PWD":/data -w /data plantomicsgwas:1.3.0 plantomicsgwas --help
#   docker run --rm plantomicsgwas:1.3.0 python -m pytest /opt/plantomicsgwas/tests -q
#
# For HPC clusters (Apptainer/Singularity), see apptainer.def or convert
# this image:  apptainer build plantomicsgwas.sif docker-daemon://plantomicsgwas:1.3.0

FROM mambaorg/micromamba:2.0.5

LABEL org.opencontainers.image.title="PlantOmicsGWAS" \
      org.opencontainers.image.version="1.3.0" \
      org.opencontainers.image.source="https://github.com/plantomicsgwas1-boop/PlantOmicsGwas_V1" \
      org.opencontainers.image.licenses="GPL-3.0-or-later"

WORKDIR /opt/plantomicsgwas

# Package sources and tests (see .dockerignore for what is left out).
COPY --chown=$MAMBA_USER:$MAMBA_USER . /opt/plantomicsgwas

# Tools from conda-forge/bioconda and the package (editable install of
# /opt/plantomicsgwas with the pangenome and test extras), exactly as in
# environment-dev.yml.
RUN micromamba install -y -n base -f environment-dev.yml \
    && micromamba clean --all --yes

# Activate the environment for RUN, docker run and docker exec.
ARG MAMBA_DOCKERFILE_ACTIVATE=1
ENV PATH=/opt/conda/bin:$PATH \
    MPLBACKEND=Agg \
    PYTHONDONTWRITEBYTECODE=1

# Fail the build if any external tool is missing or is the wrong program.
RUN python - <<'EOF'
from plantvarfilter.core.tools import TOOL_SPECS, resolve_tool_info
for name in TOOL_SPECS:
    info = resolve_tool_info(name)
    assert info is not None, f"{name} missing"
    print(f"{name:14s} {info.version}")
EOF

WORKDIR /data
CMD ["plantomicsgwas", "--help"]