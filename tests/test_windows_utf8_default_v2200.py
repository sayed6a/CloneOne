import importlib.util
import locale
from pathlib import Path


def test_repo_forces_utf8_default_encoding_for_windows_compatibility():
    root = Path(__file__).resolve().parents[1]
    sitecustomize = root / "sitecustomize.py"
    assert sitecustomize.exists()

    spec = importlib.util.spec_from_file_location("repo_sitecustomize", sitecustomize)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    assert locale.getpreferredencoding(False).upper() == "UTF-8"
