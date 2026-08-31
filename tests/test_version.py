from pathlib import Path
import tomllib

import cloneone


def test_package_version_matches_pyproject():
    project_root = Path(__file__).resolve().parents[1]
    with (project_root / "pyproject.toml").open("rb") as handle:
        metadata = tomllib.load(handle)
    assert cloneone.__version__ == metadata["project"]["version"]
