"""Job status commands sent to the scheduler (fake squeue/sacct/qstat)."""

import os
import stat

import pytest

from plantvarfilter.hpc.manager import HPCManager


def _fake(bin_dir, name, body):
    path = bin_dir / name
    path.write_text("#!/bin/sh\n" + body + "\n")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)


@pytest.fixture
def fake_bin(tmp_path, monkeypatch):
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}/usr/bin{os.pathsep}/bin")
    return bin_dir


def _manager(tmp_path, scheduler):
    cfg = tmp_path / "config.yaml"
    cfg.write_text("project: {}\n")
    return HPCManager({"hpc": {"scheduler": scheduler}}, str(cfg))


def test_slurm_running_job_uses_squeue_j(tmp_path, fake_bin):
    _fake(fake_bin, "squeue", 'printf "JOBID STATE\\n42 RUNNING args=%s\\n" "$*"')
    _fake(fake_bin, "sacct", 'echo "sacct should not run"')
    out = _manager(tmp_path, "slurm").status("42")
    assert "args=-j 42" in out
    assert "sacct" not in out


def test_slurm_finished_job_falls_back_to_sacct(tmp_path, fake_bin):
    _fake(fake_bin, "squeue", 'echo "JOBID STATE"')
    _fake(fake_bin, "sacct", 'printf "JobID State ExitCode\\n42 COMPLETED 0:0 args=%s\\n" "$*"')
    out = _manager(tmp_path, "slurm").status("42")
    assert "COMPLETED" in out
    assert "-j 42" in out


def test_slurm_purged_job_falls_back_to_sacct(tmp_path, fake_bin):
    _fake(fake_bin, "squeue", 'echo "slurm_load_jobs error: Invalid job id specified"; exit 1')
    _fake(fake_bin, "sacct", 'printf "JobID State\\n42 FAILED\\n"')
    assert "FAILED" in _manager(tmp_path, "slurm").status("42")


def test_slurm_without_job_id_lists_queue(tmp_path, fake_bin):
    _fake(fake_bin, "squeue", 'printf "queue args=[%s]\\n" "$*"')
    assert "args=[]" in _manager(tmp_path, "slurm").status()


def test_pbs_job_id_is_positional(tmp_path, fake_bin):
    _fake(fake_bin, "qstat", 'printf "args=%s\\n" "$*"')
    assert "args=42" in _manager(tmp_path, "pbs").status("42")