from cloneone import __version__
from cloneone.cli import doctor_report, streamlit_command, workbench_path


def test_workbench_is_packaged():
    path = workbench_path()
    assert path.is_file()
    assert path.name == "application.py"
    assert path.parent.name == "ui"


def test_streamlit_command_targets_packaged_workbench():
    command = streamlit_command(no_browser=True, port=8502)
    assert "streamlit" in command
    assert str(workbench_path()) in command
    assert "--server.headless" in command
    assert "8502" in command


def test_doctor_report_has_release_and_workbench():
    report = doctor_report()
    assert report["cloneone_version"] == __version__
    assert report["workbench_exists"] is True
    assert "python_packages" in report


def test_the_cli_is_a_launcher_and_performs_no_science():
    """Hold the module docstring's claim to the imports it actually makes.

    ``cloneone/cli.py`` says it computes no sequence and calls no scientific
    service. The improvement plan that prompted the December 2026 audit
    assumed a third scientific surface here to compare against the web and
    desktop applications; there is none, and M-03 records that. If a
    scientific subcommand is ever added, this test fails and the docstring has
    to be rewritten rather than left standing as a false claim.
    """
    import ast
    from pathlib import Path

    source = Path(__file__).resolve().parents[1] / "cloneone" / "cli.py"
    tree = ast.parse(source.read_text(encoding="utf-8"))

    imported: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module:
            imported.append(node.module)
        elif isinstance(node, ast.Import):
            imported.extend(alias.name for alias in node.names)

    scientific = [
        name
        for name in imported
        if name.startswith(("cloneone.services", "cloneone.core", "Bio."))
        or name in {"Bio", "sequence_utils", "mutation_tools", "alignment_tools"}
    ]
    assert scientific == [], (
        "cloneone/cli.py documents itself as a launcher that performs no "
        f"science, but it imports {scientific}. Either the import is wrong or "
        "the module docstring is."
    )


def test_the_cli_offers_only_operator_flags():
    """No flag here takes a sequence or a scientific parameter."""
    from cloneone.cli import _parser

    flags = {
        action.option_strings[0]
        for action in _parser()._actions
        if action.option_strings
    }
    assert flags == {
        "-h",
        "--version",
        "--doctor",
        "--deployment-check",
        "--summarize-security-log",
        "--web-manifest",
        "--no-browser",
        "--port",
    }
