"""External-tool resolution: identity checks, PATH order and install hints."""

import os
import stat

import pytest

from plantvarfilter.core import tools


def _fake(directory, name, output, code=0):
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / name
    lines = "".join(f"printf '%s\\n' '{line}'\n" for line in output.splitlines())
    path.write_text(f"#!/bin/sh\n{lines}exit {code}\n")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return path


@pytest.fixture()
def isolated(monkeypatch, tmp_path):
    """PATH holding only the test directories, and no bundled executables."""
    monkeypatch.setattr(tools, "_resolve_bundled", lambda spec: None)
    dirs = {k: tmp_path / k for k in ("a", "b", "c")}

    def set_path(*names):
        monkeypatch.setenv("PATH", os.pathsep.join(str(dirs[n]) for n in names))

    set_path()
    return dirs, set_path


PUTTY = "plink: Release 0.81\nBuild platform: 64-bit Unix"
PLINK19 = "PLINK v1.90b7.1 64-bit (18 Oct 2023)"
PLINK2 = "PLINK v2.00a5.10LM 64-bit Intel (8 Jan 2024)"


def test_skips_other_program_with_same_name(isolated):
    dirs, set_path = isolated
    _fake(dirs["a"], "plink", PUTTY)
    real = _fake(dirs["b"], "plink", PLINK19)
    set_path("a", "b")
    info = tools.resolve_tool_info("plink")
    assert info.path == str(real.resolve())
    assert info.version.startswith("PLINK v1.9")


def test_plink2_installed_as_plink_is_not_plink19(isolated):
    dirs, set_path = isolated
    _fake(dirs["a"], "plink", PLINK2)
    set_path("a")
    with pytest.raises(tools.ToolValidationError) as err:
        tools.resolve_tool_info("plink")
    msg = str(err.value)
    assert "not plink" in msg and "conda install" in msg and "bioconda plink" in msg


def test_only_wrong_program_gives_install_hint(isolated):
    dirs, set_path = isolated
    _fake(dirs["a"], "plink", PUTTY)
    set_path("a")
    with pytest.raises(tools.ToolValidationError, match="environment.yml"):
        tools.require_tool("plink")


def test_missing_tool_message(isolated):
    with pytest.raises(tools.ToolNotFoundError) as err:
        tools.require_tool("bcftools")
    assert "conda install -c conda-forge -c bioconda bcftools" in str(err.value)
    assert tools.resolve_tool("bcftools") is None


def test_failing_candidate_falls_through(isolated):
    dirs, set_path = isolated
    _fake(dirs["a"], "bcftools", "error: libhts.so.3 not found", code=127)
    good = _fake(dirs["b"], "bcftools", "bcftools 1.19\nUsing htslib 1.19")
    set_path("a", "b")
    assert tools.resolve_tool("bcftools") == str(good.resolve())


def test_explicit_config_must_be_the_right_tool(isolated, tmp_path):
    dirs, _ = isolated
    wrong = _fake(dirs["c"], "plink", PUTTY)
    with pytest.raises(tools.ToolValidationError, match="is not plink"):
        tools.resolve_tool_info("plink", tools={"plink": str(wrong)})
    right = _fake(dirs["c"], "plink19", PLINK19)
    assert tools.resolve_tool("plink", tools={"tools": {"plink": str(right)}}) == str(right.resolve())


def test_verify_false_returns_first_candidate(isolated):
    dirs, set_path = isolated
    first = _fake(dirs["a"], "plink", PUTTY)
    _fake(dirs["b"], "plink", PLINK19)
    set_path("a", "b")
    assert tools.resolve_tool("plink", verify=False) == str(first.resolve())


@pytest.mark.parametrize("name,output", [
    ("bcftools", "bcftools 1.19\nUsing htslib 1.19"),
    ("samtools", "samtools 1.19.2\nUsing htslib 1.19"),
    ("bgzip", "bgzip (htslib) 1.19"),
    ("tabix", "tabix (htslib) 1.19"),
    ("minimap2", "2.26-r1175"),
    ("bowtie2", "/opt/bin/bowtie2-align-s version 2.5.2\n64-bit"),
    ("bowtie2", "/env/bin/bowtie2-align-s-v256 version 2.5.5"),
    ("plink", "PLINK v1.9.0 64-bit (27 Sep 2026)"),
    ("plink2", "PLINK v2.0.0-b.1.4 64-bit (7 Nov 2026)"),
    ("bowtie2-build", "/opt/bin/bowtie2-build-s version 2.5.2"),
    ("plink2", PLINK2),
    ("fastqc", "FastQC v0.12.1"),
    ("minigraph", "0.20-r559"),
    ("vg", 'vg version v1.52.0 "Bozen"'),
])
def test_identity_patterns_accept_real_version_output(isolated, name, output):
    dirs, set_path = isolated
    _fake(dirs["a"], name, output)
    set_path("a")
    assert tools.resolve_tool_info(name).source == "PATH"


def test_identity_patterns_reject_wrong_output(isolated):
    dirs, set_path = isolated
    _fake(dirs["a"], "samtools", "bcftools 1.19")
    _fake(dirs["a"], "vg", "some other vg 2.0")
    set_path("a")
    for name in ("samtools", "vg"):
        with pytest.raises(tools.ToolValidationError):
            tools.resolve_tool_info(name)