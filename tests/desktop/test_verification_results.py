"""Sequenced Construct Validation must show its results, not stop with an error."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge

ROOT = Path(__file__).resolve().parents[2]
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
ROUTE = "sequenced-construct-validation"
# A short vector with one CDS, and a read taken from it, so the alignment is quick.
VECTOR = (
    "ATGGCTAGCAAAGGTGAAGAACTGTTCACCGGTGTTGTTCCGATTCTGGTTGAACTGGATGGTGATGTTAACGGTCATAAATTC"
    "AGCGTTAGCGGTGAAGGTGAAGGTGATGCTACCTATGGTAAACTGACCCTGAAATTCATCTGTACCACCGGTAAACTGCCGGTT"
    "CCGTGGCCGACCCTGGTTACCACCCTGACCTATGGTGTTCAGTGTTTCAGCCGTTATCCGGATCATATGAAACAGCATGATTTC"
    "TTCAAAAGCGCTATGCCGGAAGGTTATGTTCAGGAACGTACCATCTTCTTCAAAGATGATGGTAACTATAAAACCCGTGCTGAA"
    "GTTAAATTCGAAGGTGATACCCTGGTTAACCGTATCGAACTGAAAGGTATCGATTTCAAAGAAGATGGTAACATTCTGGGTCAT"
    "AAACTGGAATATAACTATAACAGCCATAACGTTTATATCATGGCTGATAAACAGAAAAACGGTATCAAAGTTAACTTCAAAATC"
)


@pytest.fixture
def library_with_run(library, write_genbank):
    project = library.create_project("P")
    folder = library.create_folder(project, "Run")
    write_genbank(
        library.root / folder / "expected_vector.gb",
        VECTOR,
        features=(("CDS", 0, 300, 1, "GOI"),),
    )
    (library.root / folder / "clone_1.fasta").write_text(f">clone_1\n{VECTOR[60:420]}\n", encoding="utf-8")
    library.scan()
    return library, folder


@pytest.fixture
def desktop(monkeypatch, library_with_run):
    library, _folder = library_with_run
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))


def _open(item_id):
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=300)
    app.session_state["desktop_route_fixture"] = ROUTE
    app.query_params["token"] = TOKEN
    app.query_params["item"] = item_id
    return app.run()


def _text(app):
    return " ".join(str(element.value) for element in list(app.markdown) + list(app.caption))


def test_sanger_reads_are_aligned_and_shown(desktop, library_with_run):
    library, folder = library_with_run
    vector = library.index.by_path(f"{folder}/expected_vector.gb")
    read = library.index.by_path(f"{folder}/clone_1.fasta")
    app = _open(vector.item_id)
    assert not app.exception
    app.button(key="use_confirmation_reference_v211").click().run()
    assert not app.exception
    picker = next(w for w in app.multiselect if "Sanger FASTA files from library" in str(w.label))
    picker.set_value([read.item_id]).run()
    assert not app.exception
    assert "Loaded 1 sequence" in _text(app)
    next(b for b in app.button if "Align and verify" in str(b.label)).click().run()
    assert not app.exception, app.exception
    assert "Read alignment map" in _text(app)
    assert app.session_state["sanger_alignments"]
    (alignment,) = app.session_state["sanger_alignments"]
    assert alignment.identity > 99
