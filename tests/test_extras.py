"""Software CloneOne uses but does not carry.

Primer3 is GPL v2, so CloneOne does not ship it. These tests fix what that
means in practice: it is reached lazily, the folder it is installed into is
on the import path, and what is missing is said in words with the line that
fixes it.
"""

import sys

import pytest

from cloneone import extras
from cloneone.services import primer3_runtime


def test_primer3_is_the_extra_cloneone_does_not_carry():
    assert extras.PRIMER3.package == "primer3-py"
    assert extras.PRIMER3.module == "primer3"
    assert "GPL" in extras.PRIMER3.licence
    assert extras.EXTRAS == (extras.PRIMER3,)


def test_the_reason_it_is_not_carried_is_the_licence():
    text = extras.PRIMER3.explain()
    assert "primer3-py" in text
    assert "General Public Licence version 2" in text
    assert "Primer design" in text


def test_the_install_line_names_the_folder_and_the_python(tmp_path):
    command = extras.PRIMER3.install_command(tmp_path)
    version = f"{sys.version_info.major}.{sys.version_info.minor}"
    assert command.startswith(f"{extras.PYTHON_COMMAND} -m pip install --target ")
    assert str(tmp_path) in command
    assert f"--python-version {version}" in command
    # Only a built wheel will do: the app's Python cannot compile one.
    assert "--only-binary=:all:" in command
    assert command.endswith("primer3-py")


def test_enabling_puts_the_extras_folder_first_on_the_path(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "path", list(sys.path))
    folder = tmp_path / "Extras"
    assert extras.enable(folder) == folder
    assert folder.is_dir()
    assert sys.path[0] == str(folder)
    # Enabling twice does not add it twice.
    extras.enable(folder)
    assert sys.path.count(str(folder)) == 1


def test_a_home_that_cannot_be_written_to_is_not_an_error(tmp_path, monkeypatch):
    blocked = tmp_path / "blocked"
    blocked.write_text("not a folder", encoding="utf-8")
    monkeypatch.setattr(sys, "path", list(sys.path))
    assert extras.enable(blocked / "Extras") == blocked / "Extras"
    assert str(blocked / "Extras") not in sys.path


# -- how the rest of CloneOne reaches it -----------------------------------


def test_primer3_is_reached_at_the_moment_it_is_used():
    """The modules that use it import without it, and say so when asked."""

    assert primer3_runtime.has_primer3() is extras.PRIMER3.available()
    if primer3_runtime.has_primer3():
        assert primer3_runtime.primer3_module().__name__ == "primer3"
        assert primer3_runtime.primer3_version()
    assert "General Public Licence version 2" in primer3_runtime.missing_message()
    assert primer3_runtime.install_command().endswith("primer3-py")


def test_the_science_modules_do_not_import_primer3_themselves():
    """Nothing imports it at the top of a file, or CloneOne would not open."""

    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    for name in (
        "cloneone/services/primer_design.py",
        "cloneone/services/primer_thermodynamics.py",
    ):
        text = (root / name).read_text(encoding="utf-8")
        assert "\nimport primer3\n" not in text, name
        assert "primer3_module()" in text, name


def test_without_primer3_the_refusal_says_why(monkeypatch):
    """A Mac with no Primer3 gets a reason, not an ImportError."""

    real_import = __import__

    def refuse(name, *args, **kwargs):
        if name == "primer3":
            raise ImportError("No module named 'primer3'")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr("builtins.__import__", refuse)
    with pytest.raises(RuntimeError) as raised:
        primer3_runtime.primer3_module()
    assert "General Public Licence version 2" in str(raised.value)
