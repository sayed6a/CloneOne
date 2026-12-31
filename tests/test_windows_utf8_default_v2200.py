"""Text crossing a boundary names its encoding, on every platform.

Some Windows Python environments default to cp1252. Until the audit of
31 December 2026 this was handled by ``sitecustomize.py`` rebinding
``locale.getpreferredencoding`` for the whole process, which worked but hid
where the dependence actually was: nine ``subprocess`` calls passed
``text=True`` with no encoding, so the JSON carrying a sequence to the folding
and matching workers, and the text coming back, were encoded with whatever the
machine's codepage happened to be.

These tests hold the properties that replaced the rebinding. They are
structural on purpose -- a runtime assertion would only exercise this machine's
locale, and the defect was about a different machine's.
"""

from __future__ import annotations

import ast
import locale
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
ENTRY_POINTS = ("app.py", "admin_app.py", "verify_cloneone.py")


def _python_sources() -> list[Path]:
    sources = sorted(ROOT.joinpath("cloneone").rglob("*.py"))
    sources += sorted(ROOT.joinpath("scripts").rglob("*.py"))
    sources += sorted(ROOT.joinpath("tools").rglob("*.py"))
    sources += [ROOT / name for name in ENTRY_POINTS]
    return [path for path in sources if path.exists()]


def _trees():
    for path in _python_sources():
        try:
            yield path, ast.parse(path.read_text(encoding="utf-8"))
        except SyntaxError:  # pragma: no cover - a parse failure is another test's job
            continue


def test_sitecustomize_does_not_rebind_the_stdlib():
    """The repository root is on sys.path, so this file runs in pytest and pip too."""
    source = (ROOT / "sitecustomize.py").read_text(encoding="utf-8")
    tree = ast.parse(source)
    assignments = [
        ast.unparse(target)
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        for target in node.targets
    ]
    assert not any(name.startswith("locale.") for name in assignments), (
        "sitecustomize must not rebind a stdlib function for the whole process"
    )
    assert locale.getpreferredencoding is locale.getpreferredencoding


def test_every_text_mode_subprocess_names_its_encoding():
    offenders = []
    for path, tree in _trees():
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            if not ast.unparse(node.func).startswith("subprocess."):
                continue
            keywords = {item.arg: item.value for item in node.keywords}
            text_mode = any(
                key in keywords
                and isinstance(keywords[key], ast.Constant)
                and keywords[key].value is True
                for key in ("text", "universal_newlines")
            )
            if text_mode and "encoding" not in keywords:
                offenders.append(f"{path.relative_to(ROOT)}:{node.lineno}")
    assert offenders == [], f"text-mode subprocess calls without encoding: {offenders}"


def test_every_text_mode_open_names_its_encoding():
    offenders = []
    for path, tree in _trees():
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            if not (isinstance(node.func, ast.Name) and node.func.id == "open"):
                continue
            keywords = {item.arg for item in node.keywords}
            mode = ""
            if len(node.args) > 1 and isinstance(node.args[1], ast.Constant):
                mode = str(node.args[1].value)
            if "b" not in mode and "encoding" not in keywords:
                offenders.append(f"{path.relative_to(ROOT)}:{node.lineno}")
    assert offenders == [], f"text-mode open() calls without encoding: {offenders}"


def test_every_path_read_and_write_names_its_encoding():
    offenders = []
    for path, tree in _trees():
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
                continue
            if node.func.attr not in {"read_text", "write_text"}:
                continue
            # Encoding may be given positionally: it is the first argument of
            # read_text and the second of write_text, after the data.
            positional = 0 if node.func.attr == "read_text" else 1
            if "encoding" in {item.arg for item in node.keywords}:
                continue
            if len(node.args) > positional:
                continue
            offenders.append(f"{path.relative_to(ROOT)}:{node.lineno}")
    assert offenders == [], f"read_text/write_text without encoding: {offenders}"


@pytest.mark.parametrize(
    "module", ("cloneone/services/rna_folding.py", "cloneone/services/transcript_matching.py")
)
def test_the_workers_are_started_in_utf8_mode(module):
    """The child's own streams have to match the encoding the parent declares."""
    source = (ROOT / module).read_text(encoding="utf-8")
    assert "'-X','utf8'" in source or '"-X", "utf8"' in source, (
        f"{module} starts its worker without -X utf8"
    )
