"""Installation files agree with each other and with the package."""

import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
INSTALLER = ROOT / "plantvarfilter" / "install_plantomicsgwas.sh"
ENV_FILE = ROOT / "environment.yml"
DEV_ENV_FILE = ROOT / "environment-dev.yml"


def _env_tools(path=ENV_FILE):
    env = yaml.safe_load(path.read_text())
    deps = [d for d in env["dependencies"] if isinstance(d, str)]
    return {d.replace(" ", "") for d in deps if not d.startswith(("python", "pip"))}


def _installer_tools():
    text = INSTALLER.read_text()
    block = re.search(r"CONDA_TOOLS=\((.*?)\n\)", text, re.S).group(1)
    return {t.replace(" ", "") for t in re.findall(r'"([^"]+)"', block)}


def test_environment_and_installer_install_the_same_tools():
    assert _env_tools() == _installer_tools() == _env_tools(DEV_ENV_FILE)


def _pip_requirements(path):
    env = yaml.safe_load(path.read_text())
    return [d for d in env["dependencies"] if isinstance(d, dict)][0]["pip"]


def test_user_environment_installs_this_release_from_pypi():
    version = re.search(r'^version = "([^"]+)"', (ROOT / "pyproject.toml").read_text(), re.M).group(1)
    assert _pip_requirements(ENV_FILE) == [f"plantomicsgwas[pangenome]=={version}"]
    assert _pip_requirements(DEV_ENV_FILE) == ['-e ".[pangenome,dev]"']


def test_environment_uses_only_conda_forge_and_bioconda():
    for path in (ENV_FILE, DEV_ENV_FILE):
        env = yaml.safe_load(path.read_text())
        assert env["channels"] == ["conda-forge", "bioconda", "nodefaults"]


def test_every_registered_tool_is_installed():
    from plantvarfilter.core.tools import TOOL_SPECS
    packages = {re.split(r"[<>=]", t)[0] for t in _env_tools()}
    for name, spec in TOOL_SPECS.items():
        assert spec.conda_package in packages, name


@pytest.mark.skipif(shutil.which("bash") is None, reason="bash not available")
def test_installer_syntax_and_help():
    subprocess.run(["bash", "-n", str(INSTALLER)], check=True)
    out = subprocess.run(["bash", str(INSTALLER), "--help"], capture_output=True, text=True)
    assert out.returncode == 0 and "--no-shell" in out.stdout
    bad = subprocess.run(["bash", str(INSTALLER), "--bogus"], capture_output=True, text=True)
    assert bad.returncode == 2


def test_installer_is_shipped_in_the_package():
    text = (ROOT / "pyproject.toml").read_text()  # tomllib needs Python 3.11
    block = re.search(r"\[tool\.setuptools\.package-data\](.*?)(\n\[|\Z)", text, re.S).group(1)
    assert '"install_plantomicsgwas.sh"' in block