"""
PlantOmicsGWAS HPC Job Templates

Generates scheduler-specific job scripts.

Supported:
- Local
- SLURM
- PBS/Torque
- LSF

Jobs activate a conda environment (hpc.conda_env) or run inside an
Apptainer/Singularity image (hpc.container).
"""

from __future__ import annotations

from pathlib import Path
from textwrap import dedent
from typing import Dict

from plantvarfilter.hpc.array import (
    build_array_job,
    lsf_array_directive,
    pbs_array_directive,
    slurm_array_directive,
)


def _abs(path: str) -> str:
    return str(Path(path).expanduser().resolve())


def _conda_activate(hpc: Dict) -> str:
    """Shell lines that make the conda environment available in a batch job.

    Batch jobs run non-interactive shells, where ~/.bashrc usually returns
    before the 'conda init' block, so 'conda activate' alone fails. An
    environment given as a path is put on PATH directly (no conda needed on
    the compute node); a name is activated through 'conda shell.bash hook'.
    """
    if hpc.get("container"):
        return ""  # the container image already provides the environment
    env = hpc.get("conda_env")
    if not env:
        return ""
    env = str(env).strip()
    return dedent(
        f"""\
        PLANTOMICS_ENV="{env}"
        if [ -d "$PLANTOMICS_ENV/bin" ]; then
            export CONDA_PREFIX="$PLANTOMICS_ENV"
            export PATH="$PLANTOMICS_ENV/bin:$PATH"
        else
            if ! command -v conda >/dev/null 2>&1; then
                set +e; source ~/.bashrc >/dev/null 2>&1; set -e
            fi
            if ! command -v conda >/dev/null 2>&1; then
                echo "ERROR: conda not found; set hpc.conda_env to the environment path" >&2
                exit 1
            fi
            eval "$(conda shell.bash hook)"
            conda activate "$PLANTOMICS_ENV"
        fi
        echo "Python: $(command -v python)"
        """
    )


CONTAINER_RUNTIMES = ("apptainer", "singularity")


def _run_command(hpc: Dict, cfg: str, workdir: str) -> str:
    """The pipeline command, inside the container image when one is set.

    hpc:
      container: /path/to/plantomicsgwas.sif      # Apptainer/Singularity image
      container_runtime: apptainer                # or singularity
      container_bind: [/scratch, /data/genomes]   # extra paths to mount

    The job's working directory (the config file's folder) is always bound.
    """
    command = f'plantomicsgwas-compute run --config "{cfg}"'
    image = hpc.get("container")
    if not image:
        return command

    runtime = str(hpc.get("container_runtime", "apptainer")).strip().lower()
    if runtime not in CONTAINER_RUNTIMES:
        raise ValueError(
            f"hpc.container_runtime must be one of {', '.join(CONTAINER_RUNTIMES)}."
        )

    binds = hpc.get("container_bind") or []
    if isinstance(binds, str):
        binds = [binds]
    paths = []
    for path in [workdir, *binds]:
        path = str(path)
        if path and path not in paths:
            paths.append(path)

    return (
        f'{runtime} exec --bind "{",".join(paths)}" "{_abs(str(image))}" '
        + command
    )


def _array_env_block(config: Dict) -> str:
    array = build_array_job(config)

    if array is None:
        return ""

    return dedent(
        f"""\
        export PLANTOMICS_ARRAY_MODE="{array.mode}"
        export PLANTOMICS_ARRAY_TASK_COUNT="{array.task_count}"
        export PLANTOMICS_ARRAY_CHUNK_SIZE="{array.chunk_size}"
        """
    )


def build_slurm_script(config: Dict, config_path: str) -> str:
    hpc = config.get("hpc", {})

    cfg = _abs(config_path)
    workdir = str(Path(cfg).parent)
    array = build_array_job(config)

    lines = [
        "#!/bin/bash",
        f"#SBATCH --job-name={hpc.get('job_name', 'plantomicsgwas')}",
        f"#SBATCH --partition={hpc.get('partition', 'compute')}",
        f"#SBATCH --nodes={hpc.get('nodes', 1)}",
        f"#SBATCH --ntasks={hpc.get('tasks_per_node', 1)}",
        f"#SBATCH --cpus-per-task={hpc.get('cpus_per_task', 8)}",
        f"#SBATCH --mem={hpc.get('memory', '32G')}",
        f"#SBATCH --time={hpc.get('time', '24:00:00')}",
    ]

    if array:
        directive = slurm_array_directive(array)
        if directive:
            lines.append(directive)

    if hpc.get("account"):
        lines.append(f"#SBATCH --account={hpc['account']}")

    if hpc.get("email"):
        lines.append(f"#SBATCH --mail-user={hpc['email']}")
        if hpc.get("mail_type"):
            lines.append(f"#SBATCH --mail-type={hpc['mail_type']}")

    body = f"""
set -e

echo "======================================"
echo " PlantOmicsGWAS HPC Job"
echo " Scheduler: SLURM"
echo "======================================"

cd "{workdir}"

{_conda_activate(hpc)}

{_array_env_block(config)}

{_run_command(hpc, cfg, workdir)}

echo "Finished."
"""

    return "\n".join(lines) + "\n\n" + dedent(body)


def build_pbs_script(config: Dict, config_path: str) -> str:
    hpc = config.get("hpc", {})

    cfg = _abs(config_path)
    workdir = str(Path(cfg).parent)
    array = build_array_job(config)

    lines = [
        "#!/bin/bash",
        f"#PBS -N {hpc.get('job_name', 'plantomicsgwas')}",
        f"#PBS -l nodes={hpc.get('nodes', 1)}:ppn={hpc.get('cpus_per_task', 8)}",
        f"#PBS -l mem={hpc.get('memory', '32G')}",
        f"#PBS -l walltime={hpc.get('time', '24:00:00')}",
    ]

    if array:
        directive = pbs_array_directive(array)
        if directive:
            lines.append(directive)

    body = f"""
set -e

echo "======================================"
echo " PlantOmicsGWAS HPC Job"
echo " Scheduler: PBS"
echo "======================================"

cd "{workdir}"

{_conda_activate(hpc)}

{_array_env_block(config)}

{_run_command(hpc, cfg, workdir)}

echo "Finished."
"""

    return "\n".join(lines) + "\n\n" + dedent(body)


def build_lsf_script(config: Dict, config_path: str) -> str:
    hpc = config.get("hpc", {})
    job_name = hpc.get("job_name", "plantomicsgwas")

    cfg = _abs(config_path)
    workdir = str(Path(cfg).parent)
    array = build_array_job(config)

    if array:
        job_name = f"{job_name}{lsf_array_directive(array)}"

    lines = [
        "#!/bin/bash",
        f"#BSUB -J {job_name}",
        f"#BSUB -n {hpc.get('cpus_per_task', 8)}",
        f"#BSUB -M {hpc.get('memory', '32000')}",
        f"#BSUB -W {hpc.get('time', '24:00')}",
    ]

    body = f"""
set -e

echo "======================================"
echo " PlantOmicsGWAS HPC Job"
echo " Scheduler: LSF"
echo "======================================"

cd "{workdir}"

{_conda_activate(hpc)}

{_array_env_block(config)}

{_run_command(hpc, cfg, workdir)}

echo "Finished."
"""

    return "\n".join(lines) + "\n\n" + dedent(body)


def build_local_script(config_path: str) -> str:
    cfg = _abs(config_path)
    workdir = str(Path(cfg).parent)

    return dedent(
        f"""\
        #!/bin/bash

        set -e

        cd "{workdir}"

        plantomicsgwas-compute run --config "{cfg}"
        """
    )