#!/usr/bin/env bash
# ==============================================================================
# PlantOmicsGWAS - one-shot installer (workstation or HPC account)
#
# What this does, in order:
#   1. Finds conda/mamba, or installs Miniforge into $HOME (no admin rights)
#   2. Creates a dedicated environment with every external tool the
#      workflows call: samtools, bcftools, htslib (bgzip/tabix), bowtie2,
#      minimap2, FastQC, PLINK 1.9, PLINK 2, vg and minigraph
#      (the same tool set as environment.yml)
#   3. Installs the PlantOmicsGWAS Python package from PyPI with the
#      pangenome extra
#   4. Checks every tool by its version output (a different program with
#      the same name, e.g. PuTTY's 'plink', is reported) and the CLI
#
# Usage:
#   bash install_plantomicsgwas.sh [environment_name] [--no-shell]
#
#   environment_name   default: plantomicsgwas
#   --no-shell         do not open an activated shell at the end
#                      (for batch jobs and scripted installs)
#
# Environment variables:
#   PLANTOMICSGWAS_SPEC  pip requirement to install
#                        (default: "plantomicsgwas[pangenome]")
#
# Windows: run this inside WSL2; several bioconda tools have no native
# Windows build.
# ==============================================================================

set -euo pipefail

ENV_NAME="plantomicsgwas"
OPEN_SHELL=1
for arg in "$@"; do
    case "$arg" in
        --no-shell) OPEN_SHELL=0 ;;
        -h|--help)
            sed -n '2,28p' "$0"
            exit 0 ;;
        -*) echo "[ERROR] Unknown option: $arg" >&2; exit 2 ;;
        *)  ENV_NAME="$arg" ;;
    esac
done

PYTHON_VERSION="3.11"
PACKAGE_SPEC="${PLANTOMICSGWAS_SPEC:-plantomicsgwas[pangenome]}"

# Keep in step with environment.yml (checked by tests/test_install_files.py).
CONDA_TOOLS=(
    "samtools>=1.17"
    "bcftools>=1.17"
    "htslib>=1.17"
    "bowtie2>=2.5"
    "minimap2>=2.26"
    "fastqc"
    "plink=1.90"
    "plink2"
    "vg>=1.50"
    "minigraph>=0.20"
)

echo "=============================================="
echo " PlantOmicsGWAS installer"
echo " Environment name : $ENV_NAME"
echo " Python version   : $PYTHON_VERSION"
echo " Package          : $PACKAGE_SPEC"
echo "=============================================="
echo ""

# ------------------------------------------------------------------
# 1. Find or install conda/mamba
# ------------------------------------------------------------------
if command -v mamba >/dev/null 2>&1; then
    CONDA_BASE="$(conda info --base 2>/dev/null || mamba info --base)"
    CONDA_CMD=mamba
elif command -v conda >/dev/null 2>&1; then
    CONDA_BASE="$(conda info --base)"
    CONDA_CMD=conda
else
    echo "[INFO] No conda/mamba found on this system."
    echo "[INFO] Installing Miniforge into \$HOME/miniforge3 (no admin rights needed) ..."

    OS_NAME="$(uname)"
    ARCH_NAME="$(uname -m)"
    INSTALLER_URL="https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-${OS_NAME}-${ARCH_NAME}.sh"

    curl -fL -o "$HOME/miniforge_installer.sh" "$INSTALLER_URL"
    bash "$HOME/miniforge_installer.sh" -b -p "$HOME/miniforge3"
    rm -f "$HOME/miniforge_installer.sh"

    CONDA_BASE="$HOME/miniforge3"
    CONDA_CMD=mamba
fi

# shellcheck disable=SC1091
source "${CONDA_BASE}/etc/profile.d/conda.sh"
command -v mamba >/dev/null 2>&1 || CONDA_CMD=conda

echo "[INFO] Using package manager : $CONDA_CMD"
echo "[INFO] Conda base            : $CONDA_BASE"
echo ""

# ------------------------------------------------------------------
# 2. Create (or reuse) the environment with all external tools
# ------------------------------------------------------------------
# Only conda-forge and bioconda are used (--override-channels), so the
# result does not depend on the channels in the user's ~/.condarc.
if conda env list | grep -qE "^${ENV_NAME}[[:space:]]"; then
    echo "[INFO] Environment '$ENV_NAME' already exists - updating its tools."
    "$CONDA_CMD" install -y -n "$ENV_NAME" \
        --override-channels -c conda-forge -c bioconda \
        "${CONDA_TOOLS[@]}"
else
    echo "[INFO] Creating environment '$ENV_NAME' with bioinformatics tools..."
    "$CONDA_CMD" create -y -n "$ENV_NAME" \
        --override-channels -c conda-forge -c bioconda \
        python="$PYTHON_VERSION" pip \
        "${CONDA_TOOLS[@]}"
fi

conda activate "$ENV_NAME"
echo "[INFO] Environment activated: $(python3 --version)"
echo ""

# ------------------------------------------------------------------
# 3. Install the Python package
# ------------------------------------------------------------------
echo "[INFO] Upgrading pip..."
python3 -m pip install --upgrade pip --quiet

echo "[INFO] Installing $PACKAGE_SPEC ..."
python3 -m pip install --upgrade "$PACKAGE_SPEC"
echo ""

# ------------------------------------------------------------------
# 4. Verify everything actually works
# ------------------------------------------------------------------
echo "=============================================="
echo " Verifying installation"
echo "=============================================="

STATUS=0
python3 - <<'PYEOF' || STATUS=1
import sys
from plantvarfilter.core.tools import ExternalToolError, resolve_tool_info

tools = ["bcftools", "samtools", "bgzip", "tabix", "bowtie2", "bowtie2-build",
         "minimap2", "fastqc", "plink", "plink2", "vg", "minigraph"]
failed = []
print()
for tool in tools:
    try:
        info = resolve_tool_info(tool)
        status, detail = ("OK     ", f"{info.version}  ({info.path})") if info else ("MISSING", "")
    except ExternalToolError as exc:
        status, detail = ("WRONG  ", str(exc).splitlines()[0])
    if status != "OK     ":
        failed.append(tool)
    print(f"  [{status}] {tool:14} {detail}")
print()
sys.exit(1 if failed else 0)
PYEOF

if plantomicsgwas --help >/dev/null 2>&1 && plantomicsgwas-compute list-steps >/dev/null 2>&1; then
    echo "  [OK     ] plantomicsgwas and plantomicsgwas-compute commands"
else
    echo "  [FAILED ] plantomicsgwas / plantomicsgwas-compute did not start"
    STATUS=1
fi

echo ""
if [ "$STATUS" -ne 0 ]; then
    echo "[ERROR] Some checks failed (see above)." >&2
    exit 1
fi

echo "=============================================="
echo " Done! Environment '$ENV_NAME' is ready."
echo "=============================================="
echo ""
echo "Activate it in a new shell with:"
echo "    conda activate ${ENV_NAME}"
echo ""
echo "IMPORTANT for multi-node HPC clusters:"
echo "  This environment must be visible from every compute node that will"
echo "  run a job - not just the login node. This is normally true if"
echo "  \$HOME (or wherever conda is installed) is on a shared filesystem"
echo "  (NFS / Lustre / GPFS). Otherwise use the container image instead."
echo ""
echo "For SLURM/PBS/LSF job scripts, add this to the config's hpc: section"
echo "so every submitted job activates the environment automatically:"
echo ""
echo "    hpc:"
echo "      conda_env: ${CONDA_BASE}/envs/${ENV_NAME}"
echo ""

if [ "$OPEN_SHELL" -eq 1 ] && [ -t 0 ] && [ -t 1 ]; then
    echo "Opening a shell with the environment activated (type 'exit' to leave)."
    # shellcheck disable=SC2016
    exec bash --rcfile <(echo "source \"${CONDA_BASE}/etc/profile.d/conda.sh\"; conda activate ${ENV_NAME}; PS1='(${ENV_NAME}) \\u@\\h:\\w\\$ '")
fi