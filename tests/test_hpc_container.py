"""HPC job scripts: conda environment or Apptainer/Singularity image."""

import pytest

from plantvarfilter.hpc.templates import (
    build_lsf_script, build_pbs_script, build_slurm_script)

BUILDERS = [build_slurm_script, build_pbs_script, build_lsf_script]


def _cfg(tmp_path, **hpc):
    cfg = tmp_path / "run" / "config.yaml"
    cfg.parent.mkdir()
    cfg.write_text("x: 1\n")
    return {"hpc": hpc}, str(cfg)


@pytest.mark.parametrize("build", BUILDERS)
def test_conda_environment(tmp_path, build):
    config, path = _cfg(tmp_path, conda_env="plantomicsgwas")
    script = build(config, path)
    assert 'PLANTOMICS_ENV="plantomicsgwas"' in script
    assert 'eval "$(conda shell.bash hook)"' in script
    assert 'conda activate "$PLANTOMICS_ENV"' in script
    assert f'plantomicsgwas-compute run --config "{path}"' in script
    assert "apptainer" not in script
    # ~/.bashrc is not sourced unconditionally (it can abort 'set -e' jobs)
    assert "\nsource ~/.bashrc" not in script


def _run_activation(tmp_path, env_value, path_value):
    """Execute the generated activation lines in a clean, non-interactive bash."""
    import subprocess
    from plantvarfilter.hpc.templates import _conda_activate
    block = _conda_activate({"conda_env": env_value})
    script = tmp_path / "activate.sh"
    script.write_text("set -e\n" + block + 'echo "PATH=$PATH"\n')
    return subprocess.run(["bash", "--noprofile", "--norc", str(script)],
                          capture_output=True, text=True,
                          env={"PATH": path_value, "HOME": str(tmp_path)})


def test_environment_path_works_without_conda(tmp_path):
    env = tmp_path / "envs" / "plantomicsgwas"
    (env / "bin").mkdir(parents=True)
    out = _run_activation(tmp_path, str(env), "/usr/bin:/bin")
    assert out.returncode == 0, out.stderr
    assert f"PATH={env}/bin:" in out.stdout


def test_environment_name_without_conda_fails_clearly(tmp_path):
    (tmp_path / ".bashrc").write_text("case $- in *i*) ;; *) return;; esac\nfalse\n")
    out = _run_activation(tmp_path, "plantomicsgwas", "/usr/bin:/bin")
    assert out.returncode == 1
    assert "set hpc.conda_env to the environment path" in out.stderr


@pytest.mark.parametrize("build", BUILDERS)
def test_container_image(tmp_path, build):
    sif = tmp_path / "images" / "plantomicsgwas.sif"
    config, path = _cfg(tmp_path, conda_env="ignored", container=str(sif),
                        container_bind=["/scratch", "/data"])
    script = build(config, path)
    workdir = str(tmp_path / "run")
    expected = (f'apptainer exec --bind "{workdir},/scratch,/data" "{sif}" '
                f'plantomicsgwas-compute run --config "{path}"')
    assert expected in script
    assert "conda activate" not in script


def test_singularity_runtime_and_validation(tmp_path):
    config, path = _cfg(tmp_path, container="img.sif", container_runtime="Singularity",
                        container_bind="/scratch")
    assert "singularity exec --bind" in build_slurm_script(config, path)
    config["hpc"]["container_runtime"] = "docker"
    with pytest.raises(ValueError, match="container_runtime"):
        build_slurm_script(config, path)