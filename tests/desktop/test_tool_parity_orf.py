"""The native ORF Finder and the web page must agree, given the same input."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.desktop.tools.orf_finder import OrfFinderScreen
from cloneone.services.orf_exports import candidate_csv, candidate_dna_fasta, candidate_table_rows
from cloneone.ui.sequence_input import INPUT_DOCS_KEY

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
KANR = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
    "TTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTGGTTGATGCGAGTGATTTTGATGAC"
    "GAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCATTCTCACCGGATTCAGTCGTCACTCAT"
    "GGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGTATTGATGTTGGACGAGTCGGAATCGCAGAC"
    "CGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCTTCATTACAGAAACGGCTTTTTCAAAAATATGGT"
    "ATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGATGAGTTTTTCTAA"
)


@pytest.fixture
def item(library, write_genbank, monkeypatch):
    project = library.create_project("P")
    folder = library.create_folder(project, "Inserts")
    write_genbank(library.root / folder / "KanR.gb", KANR)
    library.scan()
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    return library.index.by_path(f"{folder}/KanR.gb")


def _web_run(item_id: str) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = "orf-finder"
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item_id
    app.run()
    assert not app.exception
    assert app.session_state[INPUT_DOCS_KEY], "the web page did not load the library item"
    app.button(key="run_orf_finder_v2139").click().run()
    assert not app.exception
    return app


def _native_run(library, item_id, qtbot) -> OrfFinderScreen:
    screen = OrfFinderScreen(library, item_id=item_id)
    qtbot.addWidget(screen)
    with qtbot.waitSignal(screen.runFinished, timeout=30000):
        screen.run_bar.button.click()
    return screen


def test_both_screens_find_the_same_orf_candidates(item, library, qtbot):
    web = _web_run(item.item_id)
    native = _native_run(library, item.item_id, qtbot)
    web_envelope = web.session_state["orf_finder_result_v2139"]
    web_rows = candidate_table_rows(web_envelope, show_protein_length=False)
    native_rows = [native.table.row_at(row) for row in range(native.table.row_count())]
    assert native_rows == web_rows
    assert [row["Candidate"] for row in native_rows] == [
        candidate["candidate_id"] for candidate in web_envelope.results["candidates"]
    ]


def test_both_screens_export_the_same_bytes(item, library, qtbot):
    web = _web_run(item.item_id)
    native = _native_run(library, item.item_id, qtbot)
    web_envelope = web.session_state["orf_finder_result_v2139"]
    web_document = web.session_state["orf_finder_input_v2139"]

    saved = []
    native.resultProduced.connect(lambda output, ids: saved.append(output))
    native.table.select_row(0)
    native.save_button("Save ORF candidates as CSV to library").click()
    native.save_button("Save selected ORF DNA as FASTA to library").click()

    assert saved[0].data.decode() == candidate_csv(web_envelope)
    first_candidate = web_envelope.results["candidates"][0]
    assert saved[1].data.decode() == candidate_dna_fasta(web_document, first_candidate)
    assert saved[0].file_name == f"{web_document.name}_orf_candidates.csv"


def test_both_screens_report_the_same_classification_and_warnings(item, library, qtbot):
    web = _web_run(item.item_id)
    native = _native_run(library, item.item_id, qtbot)
    web_envelope = web.session_state["orf_finder_result_v2139"]
    classification = web_envelope.results["classification"]
    assert native.classification_label.text() == (
        f"Sequence type: {classification['resolved']} · {classification['confidence']} · "
        f"Basis: {classification['basis']}"
    )
    assert native.result.warnings == web_envelope.warnings
