"""The run-through the build does on the finished app, done here from source."""

import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _report_module():
    spec = importlib.util.spec_from_file_location(
        "report_smoke", ROOT / "tools" / "report_smoke.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_smoke_run_passes_every_step(qtbot, tmp_path, monkeypatch):
    from cloneone import desktop_bridge
    from cloneone.desktop import smoke

    # The run points the bridge at its library; this puts the old value back after.
    monkeypatch.setenv(desktop_bridge.ENV_ROOT, str(tmp_path / "unused"))
    monkeypatch.setattr(smoke.tempfile, "mkdtemp", lambda prefix="": str(tmp_path / "work"))

    run = smoke.run(tmp_path / "smoke")
    failed = [(step.name, step.detail) for step in run.steps if not step.passed]
    assert failed == []
    names = [step.name for step in run.steps]
    assert names[0] == "open a new library" and names[-1] == "close the window"
    assert "design primers, or ask for Primer3" in names
    assert [path.name for path in run.screenshots] == [
        "1-sequence-open.png",
        "2-save-sheet.png",
        "3-primer-design.png",
        "4-tool-menu.png",
    ]
    report = json.loads(run.write_report().read_text(encoding="utf-8"))
    assert report["passed"] is True


def test_without_primer3_the_smoke_run_checks_the_tool_asks_for_it(qtbot, tmp_path, monkeypatch):
    """The built apps leave Primer3 out, so this is the path the Windows build takes."""
    from cloneone import desktop_bridge
    from cloneone.desktop import smoke

    monkeypatch.setenv(desktop_bridge.ENV_ROOT, str(tmp_path / "unused"))
    monkeypatch.setattr(smoke.tempfile, "mkdtemp", lambda prefix="": str(tmp_path / "work"))
    monkeypatch.setattr("cloneone.services.primer3_runtime.has_primer3", lambda: False)
    monkeypatch.setattr("cloneone.desktop.tools.design_primers.has_primer3", lambda: False)

    run = smoke.run(tmp_path / "smoke")
    assert [(step.name, step.detail) for step in run.steps if not step.passed] == []
    primers = next(step for step in run.steps if step.name == "design primers, or ask for Primer3")
    assert "the tool asks for primer3-py" in primers.detail


def test_the_report_becomes_annotations_and_fails_on_a_failed_step(tmp_path):
    report = _report_module()
    from PIL import Image

    Image.new("RGB", (1280, 800), "white").save(tmp_path / "1-window.png")
    data = {
        "passed": False,
        "steps": [
            {"name": "open", "passed": True, "detail": "ok", "seconds": 0.1},
            {"name": "save", "passed": False, "detail": "line one\nline two", "seconds": 0.2},
        ],
        "screenshots": ["1-window.png"],
    }
    (tmp_path / "smoke-report.json").write_text(json.dumps(data), encoding="utf-8")
    lines, passed = report.report_lines(tmp_path)
    assert passed is False
    assert lines[0].startswith("::notice title=Smoke test steps::PASS open")
    assert "%0A" in lines[0] and "\n" not in lines[0]
    assert lines[1].startswith("::error title=Smoke test failed: save::line one%0Aline two")
    assert lines[2].startswith("::notice title=Screenshot 1-window.png::data:image/jpeg;base64,")
    assert len(lines[2]) < 64_000


def test_a_missing_report_is_an_error(tmp_path):
    report = _report_module()
    (tmp_path / "exit.txt").write_text("exit code 3")
    lines, passed = report.report_lines(tmp_path)
    assert passed is False and "no report was written. exit code 3" in lines[0]
