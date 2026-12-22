import re
from importlib.metadata import version
from pathlib import Path

import rtcbook


def test_version_is_the_package_version():
    pyproject = (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text()
    assert rtcbook.__version__ == version("rtcbook") == re.search(r'(?m)^version = "([^"]+)"$', pyproject).group(1)
