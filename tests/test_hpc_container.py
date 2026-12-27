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
    assert "conda activate plantomicsgwas" in script
    assert f'plantomicsgwas-compute run --config "{path}"' in script
    assert "apptainer" not in script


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