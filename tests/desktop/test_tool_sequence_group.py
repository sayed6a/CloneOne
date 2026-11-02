"""Translate and Complement and Reverse as native screens, against the web pages."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.complement_reverse import ComplementReverseScreen
from cloneone.desktop.tools.translate import TranslateScreen
from cloneone.services.sequence_operations import SequenceOperation, fasta_export
from cloneone.services.translation import frame_protein_fasta, six_frame_translation_csv

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
EGFP = (
    "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"
    "AGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTG"
    "CCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTC"
    "TTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAG"
    "GTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCAC"
    "AAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGTAA"
)


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "EGFP.gb", EGFP)
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/EGFP.gb")


def _web(route: str, item_id: str) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = route
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item_id
    app.run()
    assert not app.exception
    return app


def _run(screen, qtbot):
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()


# -- Translate ---------------------------------------------------------------


def test_translate_runs_and_shows_every_frame(item, library, qtbot):
    screen = TranslateScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    assert screen.read_settings() == 11
    _run(screen, qtbot)
    frames = [screen.frame_box.itemData(index) for index in range(screen.frame_box.count())]
    assert frames == ["+1", "+2", "+3", "-1", "-2", "-3"]
    first = screen.result.results["six_frames"][0]
    assert screen.sequence_box.text() == first["protein_sequence"]
    assert dict(screen.metrics.pairs())["Frame"] == "+1"


def test_translate_frame_choice_changes_the_protein_shown(item, library, qtbot):
    screen = TranslateScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    screen.frame_box.setCurrentIndex(3)  # frame -1
    assert screen.selected_frame()["frame"] == "-1"
    assert screen.sequence_box.text() == screen.selected_frame()["protein_sequence"]


def test_translate_saves_the_same_files_as_the_web_page(item, library, qtbot):
    web = _web("dna-translation", item.item_id)
    web.button(key="run_translate_v2183").click().run()
    assert not web.exception
    web_result = web.session_state["translate_result_v2139"]
    web_document = web.session_state["translate_input_v2139"]

    screen = TranslateScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    _run(screen, qtbot)
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save all six-frame protein sequences as CSV to library").click()
    screen.save_button("Save selected frame protein as FASTA to library").click()

    assert saved[0].data.decode() == six_frame_translation_csv(web_document, web_result)
    assert saved[1].data.decode() == frame_protein_fasta(
        web_document, web_result.results["six_frames"][0]
    )
    assert [frame["protein_sequence"] for frame in screen.result.results["six_frames"]] == [
        frame["protein_sequence"] for frame in web_result.results["six_frames"]
    ]


# -- Complement and Reverse --------------------------------------------------


def test_complement_reverse_waits_for_an_operation(item, library, qtbot):
    screen = ComplementReverseScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    assert not screen.run_bar.button.isEnabled()
    assert screen.run_bar.status_label.text() == "Select an operation to run."
    screen.operation_checks[SequenceOperation.REVERSE_COMPLEMENT].setChecked(True)
    assert screen.run_bar.button.isEnabled()
    assert screen.read_settings() == ["Reverse complement"]


def test_complement_reverse_produces_the_web_sequences_and_files(item, library, qtbot):
    web = _web("reverse-complement", item.item_id)
    picker = next(w for w in web.multiselect if "Operations" in str(w.label))
    picker.set_value(["Complement", "Reverse complement"]).run()
    web.button(key="run_complement_reverse_v2138").click().run()
    assert not web.exception
    web_rows = web.session_state["complement_reverse_result_v2138"].results["operations"]

    screen = ComplementReverseScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    screen.operation_checks[SequenceOperation.COMPLEMENT].setChecked(True)
    screen.operation_checks[SequenceOperation.REVERSE_COMPLEMENT].setChecked(True)
    _run(screen, qtbot)

    native_rows = screen.result.results["operations"]
    assert [row["output_sequence"] for row in native_rows] == [
        row["output_sequence"] for row in web_rows
    ]
    saved = []
    screen.resultProduced.connect(lambda output, ids: saved.append(output))
    screen.save_button("Save complement sequence as FASTA to library").click()
    assert saved[0].data.decode() == fasta_export(
        screen.document.name, SequenceOperation.COMPLEMENT, web_rows[0]["output_sequence"]
    )
    assert saved[0].file_name == "EGFP_complement.fasta"


def test_complement_reverse_shows_each_sequence_it_made(item, library, qtbot):
    screen = ComplementReverseScreen(library, item_id=item.item_id)
    qtbot.addWidget(screen)
    screen.operation_checks[SequenceOperation.REVERSE].setChecked(True)
    _run(screen, qtbot)
    from cloneone.desktop.tools.widgets import SequenceBox

    assert screen.result.results["operations"][0]["output_sequence"] == EGFP[::-1]
    boxes = screen.results_area.findChildren(SequenceBox)
    assert [box.text() for box in boxes] == [EGFP[::-1]]
    assert [button.text() for button in screen.save_buttons()] == [
        "Save reverse sequence as FASTA to library"
    ]
