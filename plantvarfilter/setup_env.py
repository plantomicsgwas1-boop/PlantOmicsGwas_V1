"""
PlantOmicsGWAS - HPC environment setup command.

This provides the `plantomicsgwas-setup-env` console command, which runs
the bundled install_plantomicsgwas.sh script shipped inside this package.

Why this exists:
Researchers on a fresh HPC account often have no conda, no bcftools/
samtools/plink, and no Python environment prepared. This command
bootstraps all of that in one step, entirely from the package installed
via PyPI -- no external download, no GitHub link required.

Usage:
    pip install plantomicsgwas
    plantomicsgwas-setup-env [environment_name] [--no-shell]

The new environment gets the same PlantOmicsGWAS version as the one that
runs this command (override with PLANTOMICSGWAS_SPEC).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path


def main() -> None:
    script_path = Path(__file__).resolve().parent / "install_plantomicsgwas.sh"

    if not script_path.exists():
        print(
            f"[ERROR] Bundled installer script not found at: {script_path}\n"
            f"This is a packaging issue -- please report it.",
            file=sys.stderr,
        )
        sys.exit(1)

    # Install the same release into the new environment as the one running
    # this command, unless the user chose another requirement.
    env = os.environ.copy()
    if "PLANTOMICSGWAS_SPEC" not in env:
        try:
            from importlib.metadata import version
            env["PLANTOMICSGWAS_SPEC"] = f"plantomicsgwas[pangenome]=={version('PlantOmicsGwas')}"
        except Exception:
            pass

    cmd = ["bash", str(script_path), *sys.argv[1:]]

    result = subprocess.run(cmd, env=env)
    sys.exit(result.returncode)


if __name__ == "__main__":
    main()