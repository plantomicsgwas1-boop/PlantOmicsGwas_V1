import re
from pathlib import Path

import plantvarfilter


def test_version_matches_pyproject():
    text = (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text()
    expected = re.search(r'^version\s*=\s*"([^"]+)"', text, re.M).group(1)
    assert plantvarfilter.__version__ == expected