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
