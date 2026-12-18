"""CRISPR Guide Finder as a native screen, against the web page."""

import csv
import io
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.crispr_guide_finder import CrisprGuideFinderScreen
from cloneone.services.crispr_design import find_guides, guide_csv, guide_rows
from cloneone.services.crispr_rules import crispr_systems, effector_label, effector_rules

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
TARGET = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
)
BACKGROUND = TARGET[30:120] + "GGGCCCTTTAAAGGGCCCTTTAAAGGGCCC"


def _science(rows: list[dict]) -> list[dict]:
    """The rows without ``candidate_id``.

    ``candidate_id`` is a hash of the loaded record's id, which is a fresh
    identifier on every load, so two loads of the same file never share it.
    Everything else in the row is the science and must match.
    """

    return [{key: value for key, value in row.items() if key != "candidate_id"} for row in rows]


def _csv_science(text: str) -> list[list[str]]:
    rows = list(csv.reader(io.StringIO(text)))
    header = rows[0]
    assert "candidate_id" in header
    keep = [index for index, name in enumerate(header) if name != "candidate_id"]
    return [[row[index] for index in keep] for row in rows]


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "target.gb", TARGET)
    (library.root / folder / "background.fasta").write_text(f">bg\n{BACKGROUND}\n", encoding="utf-8")
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/target.gb")


@pytest.fixture
def screen(qtbot, library, item):
    widget = CrisprGuideFinderScreen(library, item_id=item.item_id)
    qtbot.addWidget(widget)
    return widget


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=120000):
        screen.run_bar.button.click()


def test_the_effectors_follow_the_chosen_system(screen):
    system = screen.system_box.currentText()
    assert system in crispr_systems()
    labels = [screen.effector_box.itemText(i) for i in range(screen.effector_box.count())]
    assert labels == [effector_label(rule) for rule in effector_rules(system)]
    rule = screen.rule()
    lengths = [screen.guide_length.itemData(i) for i in range(screen.guide_length.count())]
    assert lengths == list(rule.guide_lengths)
    assert screen.guide_length.currentData() == rule.default_guide_length
    assert rule.pam_iupac in screen.rule_note.text()


def test_an_impossible_gc_window_stops_the_run(screen):
    screen.minimum_gc.setValue(80.0)
    screen.maximum_gc.setValue(20.0)
    assert not screen.run_bar.button.isEnabled()
    assert "GC threshold" in screen.run_bar.status_label.text()
    screen.maximum_gc.setValue(90.0)
    assert screen.run_bar.button.isEnabled()


def test_the_candidates_are_the_services_candidates(screen, qtbot):
    _run(screen, qtbot)
    expected = find_guides(screen.document, **screen.read_settings())
    rows = [screen.guide_table.row_at(i) for i in range(screen.guide_table.row_count())]
    assert rows == guide_rows(expected)
    assert dict(screen.metrics.pairs())["PAM site"] == expected.results["rule"]["pam_iupac"]
    assert screen.shown_sections() == ["Candidate guides"]


def test_the_guide_csv_is_the_service_csv(screen, qtbot):
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save guide candidates as CSV to library").click()
    assert saved[0].data.decode() == guide_csv(screen.result)
    assert saved[0].file_name == "target_crispr_guides.csv"


def test_the_off_target_screen_needs_guides_and_a_background(screen, qtbot, library):
    _run(screen, qtbot)
    screen.screen_button.click()
    assert "at least one guide" in screen.off_target_note.text()
    screen.guide_choice.item(0).setSelected(True)
    screen.screen_button.click()
    assert "background" in screen.off_target_note.text()


def test_the_off_target_screen_reports_its_matches(screen, qtbot, library):
    from cloneone.desktop.item_reader import read_item

    _run(screen, qtbot)
    record = library.index.by_path("Sequence Library/P/Inserts/background.fasta")
    screen.backgrounds = read_item(library.root / record.rel_path).documents
    screen.guide_choice.item(0).setSelected(True)
    screen.screen_button.click()
    assert "match(es) within" in screen.off_target_note.text()
    assert "Save off-target results as CSV to library" in [
        button.text() for button in screen.save_buttons()
    ]


def test_both_screens_find_the_same_guides(item, library, qtbot):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "crispr-guide-finder"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item.item_id
    app.run()
    assert not app.exception
    app.button(key="crispr_guide_run_v2144").click().run()
    assert not app.exception
    web = app.session_state["crispr_guide_result_v2144"]

    screen = CrisprGuideFinderScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    assert _science(guide_rows(screen.result)) == _science(guide_rows(web))
    assert _csv_science(guide_csv(screen.result)) == _csv_science(guide_csv(web))
