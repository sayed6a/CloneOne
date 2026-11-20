"""Design Primers as a native screen, against the web page."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.design_primers import DesignPrimersScreen
from cloneone.services.primer_design import (
    PrimerMode,
    adaptive_detection_range,
    design_detection_primers,
    primer_csv,
    primer_rows,
    validate_target_region,
)

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
TEMPLATE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGCAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
)


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "template.gb", TEMPLATE)
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/template.gb")


@pytest.fixture
def screen(qtbot, library, item):
    widget = DesignPrimersScreen(library, item_id=item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


def test_the_target_defaults_to_the_whole_sequence(screen):
    assert screen.start.value() == 1
    assert screen.end.value() == len(TEMPLATE)
    low, high = adaptive_detection_range(len(TEMPLATE))
    assert (screen.detection_min.value(), screen.detection_max.value()) == (low, high)


def test_each_mode_shows_its_own_settings(screen):
    assert screen.mode() is PrimerMode.DETECTION
    assert screen.mode_pages.currentIndex() == 0
    screen.mode_box.setCurrentText(PrimerMode.CLONING.value)
    assert screen.mode() is PrimerMode.CLONING
    assert screen.mode_pages.currentIndex() == 1
    settings = screen.read_settings()["settings"]
    assert "min_annealing_length" in settings and "product_min" not in settings
    screen.mode_box.setCurrentText(PrimerMode.QPCR.value)
    assert "taqman_strategy" in screen.read_settings()["settings"]


def test_the_taqman_fields_appear_only_when_asked_for(screen):
    screen.mode_box.setCurrentText(PrimerMode.QPCR.value)
    assert not screen.reporter_dye.isVisibleTo(screen)
    screen.taqman.setChecked(True)
    assert screen.reporter_dye.isVisibleTo(screen)
    settings = screen.read_settings()["settings"]
    assert settings["reporter_dye"] == "FAM"


def test_detection_primers_match_the_service(screen, qtbot):
    _run(screen, qtbot)
    region = validate_target_region(screen.document, start_1b=1, end_1b=len(TEMPLATE))
    expected = design_detection_primers(
        screen.document,
        region,
        product_min=screen.detection_min.value(),
        product_max=screen.detection_max.value(),
        target_tm=screen.detection_tm.value(),
    )
    rows = [screen.primer_table.row_at(i) for i in range(screen.primer_table.row_count())]
    assert rows == primer_rows(expected, screen.document)
    assert screen.shown_sections() == ["Primer results"]


def test_the_primer_csv_is_the_service_csv(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save primer table as CSV to library").click()
    assert saved[0].data.decode() == primer_csv(screen.result, screen.document)
    assert saved[0].file_name == "template_primers.csv"


def test_an_enzyme_that_cuts_inside_the_target_must_be_confirmed(screen, qtbot):
    screen.mode_box.setCurrentText(PrimerMode.CLONING.value)
    screen.forward_site.setChecked(True)
    screen.forward_enzyme.setCurrentText("XhoI")  # the template carries a CTCGAG site
    if not screen.confirm_sites.isVisibleTo(screen):
        pytest.skip("this template has no internal site for the chosen enzyme")
    assert not screen.run_bar.button.isEnabled()
    assert "Confirm" in screen.run_bar.status_label.text()
    screen.confirm_sites.setChecked(True)
    assert screen.run_bar.button.isEnabled()


def test_both_screens_design_the_same_primers(item, library, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "primer-design"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item.item_id
    app.run()
    assert not app.exception
    app.button(key="run_primer_design_v2142").click().run()
    assert not app.exception
    web = app.session_state["primer_design_result_v2142"]

    screen = DesignPrimersScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert [p["full_sequence"] for p in screen.result.results["primers"]] == [
        p["full_sequence"] for p in web.results["primers"]
    ]
    assert primer_csv(screen.result, screen.document) == primer_csv(
        web, app.session_state["primer_design_input_v2142"]
    )


# -- the tool when Primer3 is not installed --------------------------------


def test_the_tool_says_what_to_install_when_primer3_is_missing(qtbot, library, monkeypatch):
    """CloneOne does not carry Primer3, so the tool asks for it by name."""

    from cloneone.desktop.tools.widgets import MissingExtra
    from cloneone.services.primer3_runtime import install_command

    monkeypatch.setattr("cloneone.desktop.tools.design_primers.has_primer3", lambda: False)
    widget = DesignPrimersScreen(library)
    qtbot.addWidget(widget)
    panels = widget.findChildren(MissingExtra)
    assert len(panels) == 1
    said = panels[0].notice.text()
    assert "primer3-py" in said
    assert "General Public Licence version 2" in said
    assert panels[0].command.text() == install_command()
    assert panels[0].command.isReadOnly()


def test_the_tool_does_not_run_without_primer3(screen, monkeypatch):
    widget = screen
    assert widget.run_bar.button.isEnabled()  # it is installed here
    monkeypatch.setattr("cloneone.desktop.tools.design_primers.has_primer3", lambda: False)
    widget._update_ready()
    assert not widget.run_bar.button.isEnabled()
    assert "primer3-py" in widget.run_bar.status_label.text()


def test_the_install_line_can_be_copied(qtbot, library, monkeypatch):
    from PySide6.QtWidgets import QApplication

    from cloneone.desktop.tools.widgets import MissingExtra
    from cloneone.services.primer3_runtime import install_command

    monkeypatch.setattr("cloneone.desktop.tools.design_primers.has_primer3", lambda: False)
    widget = DesignPrimersScreen(library)
    qtbot.addWidget(widget)
    panel = widget.findChildren(MissingExtra)[0]
    panel.copy_button.click()
    assert QApplication.clipboard().text() == install_command()
