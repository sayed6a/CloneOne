"""Design Primers as a native screen, against the web page."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.design_primers import DesignPrimersScreen
from cloneone.services.primer_design import (
    PrimerMode,
    adaptive_detection_range,
    analyze_local_specificity,
    design_detection_primers,
    off_target_site_rows,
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
    # The screen searches every design for off-target sites, so the service
    # envelope is searched too before the rows are compared.
    analyze_local_specificity(expected, screen.document, [])
    rows = [screen.primer_table.row_at(i) for i in range(screen.primer_table.row_count())]
    assert rows == primer_rows(expected, screen.document)
    assert screen.shown_sections() == ["Primer results"]


def test_the_off_target_search_runs_with_every_design(screen, qtbot):
    """No background is needed: the target itself is searched and reported."""

    _run(screen, qtbot)
    specificity = screen.result.results["specificity"]
    assert specificity["background_record_count"] == 0
    assert "genome-wide specificity was not assessed" in specificity["background_statement"]
    assert screen.has_result_section("Off-target analysis")
    assert screen.off_target_table is not None
    rows = [
        screen.off_target_table.row_at(index)
        for index in range(screen.off_target_table.row_count())
    ]
    assert rows == off_target_site_rows(screen.result)


def test_an_off_target_site_in_the_template_is_listed(qtbot, library, write_genbank, monkeypatch):
    """A primer that binds twice in its own template is reported, and shown."""

    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    # The first 120 bases again at the far end: whichever forward primer
    # Primer3 picks near the start has a second, exact site downstream.
    repeated = TEMPLATE + "GGTTCCAATTGGAACCTTAACGGTTCCAA" + TEMPLATE[:120]
    write_genbank(library.root / folder / "repeat.gb", repeated)
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    record = library.index.by_path(f"{folder}/repeat.gb")
    screen = DesignPrimersScreen(library, item_id=record.item_id)
    qtbot.addWidget(screen)
    screen.end.setValue(120)
    _run(screen, qtbot)

    sites = off_target_site_rows(screen.result)
    assert sites, "a repeated template should give at least one alternative site"
    assert screen.off_target_table.row_count() == len(sites)
    # Found, so the section opens rather than waiting behind its tick.
    assert "Off-target analysis" in screen.shown_sections()
    assert all(row["Searched"] == "Target sequence" for row in sites)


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


# -- how much room the settings ask for ------------------------------------


def test_each_mode_asks_only_for_the_height_it_needs(screen, qtbot):
    """One tall mode used to reserve its height under every other mode."""

    screen.show()
    qtbot.wait(1)
    needed = {}
    for index in range(screen.mode_box.count()):
        screen.mode_box.setCurrentIndex(index)
        page = screen.mode_pages.currentWidget()
        assert screen.mode_pages.sizeHint().height() == page.sizeHint().height()
        needed[screen.mode_box.currentText()] = page.sizeHint().height()
    assert needed["Detection primers"] < needed["Cloning primers"]


def test_the_cloning_page_hides_the_labels_of_the_fields_it_hides(screen, qtbot):
    """A hidden enzyme field used to leave its label standing over nothing."""

    screen.show()
    qtbot.wait(1)
    screen.mode_box.setCurrentText("Cloning primers")
    group = screen.cloning_group
    screen.forward_site.setChecked(False)
    assert not screen.forward_enzyme.isVisible()
    assert not group.label_for(screen.forward_enzyme).isVisible()
    assert not group.label_for(screen.forward_protective).isVisible()
    screen.forward_site.setChecked(True)
    assert screen.forward_enzyme.isVisible()
    assert group.label_for(screen.forward_enzyme).isVisible()
    assert group.label_for(screen.forward_protective).isVisible()


def test_the_sequencing_page_shows_the_rows_its_workflow_uses(screen, qtbot):
    screen.show()
    qtbot.wait(1)
    screen.mode_box.setCurrentText("Sequencing primers")
    screen.workflow_sanger.setCurrentText("Sanger")
    assert screen.upstream_context.isVisible()
    assert not screen.platform.isVisible()
    assert not screen.sequencing_forward_addition.isVisible()
    screen.workflow_sanger.setCurrentText("Long read")
    assert not screen.upstream_context.isVisible()
    assert not screen.downstream_context.isVisible()
    assert screen.platform.isVisible()
    assert screen.sequencing_group.label_for(screen.platform).isVisible()
    assert screen.sequencing_forward_addition.isVisible()


def test_the_primer_card_shows_the_melting_temperature(screen, qtbot):
    """The card read a key the primer record has not got, so it always said 0.0 degrees."""

    from PySide6.QtWidgets import QLabel

    _run(screen, qtbot)
    primers = screen.result.results["primers"]
    assert primers, "the run produced no primer to show"
    cards = [
        label.text()
        for label in screen.findChildren(QLabel)
        if "Tm " in label.text() and "\u00b7" in label.text()
    ]
    assert cards, "no primer card was rendered"
    for primer in primers:
        assert primer["tm_c"] > 0
        wanted = f"Tm {primer['tm_c']:.1f} \u00b0C"
        assert any(wanted in card for card in cards), (wanted, cards)
    assert not any("Tm 0.0 \u00b0C" in card for card in cards)
