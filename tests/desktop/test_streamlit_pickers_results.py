"""Library pickers instead of uploads, and Save … to library instead of downloads."""

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import desktop_bridge as bridge
from cloneone.ui.sequence_input import INPUT_DOCS_KEY

ROOT = Path(__file__).resolve().parents[2]
DIRECT_APP = ROOT / "tests" / "direct_route_app.py"
DESKTOP_APP = ROOT / "tests" / "desktop_engine_app.py"
TOKEN = "desktop-test-token"
PROTEIN = "MKWVTFISLLFLFSSAYSR"
EGFP = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTC"


@pytest.fixture
def web(monkeypatch):
    for name in (bridge.ENV_DESKTOP, bridge.ENV_TOKEN, bridge.ENV_ROOT):
        monkeypatch.delenv(name, raising=False)


@pytest.fixture
def desktop(monkeypatch, library):
    monkeypatch.setenv(bridge.ENV_DESKTOP, "1")
    monkeypatch.setenv(bridge.ENV_TOKEN, TOKEN)
    monkeypatch.setenv(bridge.ENV_ROOT, str(library.root))
    project = library.create_project("P")
    return library.create_folder(project, "Inserts")


def _desktop(route: str, item_id: str | None = None) -> AppTest:
    app = AppTest.from_file(str(DESKTOP_APP), default_timeout=60)
    app.session_state["desktop_route_fixture"] = route
    app.query_params["token"] = TOKEN
    if item_id:
        app.query_params["item"] = item_id
    return app.run()


def _library_picker(app):
    return next(box for box in app.selectbox if "from library" in str(box.label))


def _inputs(app, route="protein-analysis"):
    noted = app.session_state[bridge.SESSION_INPUTS_KEY][route]
    return list(dict.fromkeys(item for ids in noted.values() for item in ids))


def test_web_uploader_unchanged_without_env(web):
    app = AppTest.from_file(str(DIRECT_APP), default_timeout=60)
    app.session_state["direct_route_slug_v2180"] = "protein-analysis"
    app.run()
    assert not app.exception
    assert "Sequence source" in [radio.label for radio in app.radio]
    assert not any("from library" in str(box.label) for box in app.selectbox)


def test_empty_library_explains_how_to_add_items(desktop):
    app = _desktop("protein-analysis")
    assert not app.exception
    assert any("No matching files in your CloneOne library" in str(i.value) for i in app.info)
    assert app.button(key="protein_analysis_v2180_load_library").disabled


def test_shared_input_has_no_paste_or_upload_in_desktop(desktop, library):
    library.new_sequence(desktop, "albumin peptide", f">alb\n{PROTEIN}")
    app = _desktop("protein-analysis")
    assert not app.exception
    assert "Sequence source" not in [radio.label for radio in app.radio]
    assert "Input category" not in [box.label for box in app.selectbox]
    assert len(app.text_area) == 0
    assert _library_picker(app).label == "Choose a sequence file from library"
    captions = " ".join(str(caption.value) for caption in app.caption)
    assert "not saved by CloneOne" not in captions


def test_handed_item_is_preloaded_once(desktop, library):
    record = library.new_sequence(desktop, "albumin peptide", f">alb\n{PROTEIN}")
    app = _desktop("protein-analysis", record.item_id)
    assert not app.exception
    documents = app.session_state[INPUT_DOCS_KEY]
    assert [doc.sequence for doc in documents] == [PROTEIN]
    assert _inputs(app) == [record.item_id]
    app.session_state[INPUT_DOCS_KEY] = []
    app.run()
    assert app.session_state[INPUT_DOCS_KEY] == []


def test_picker_returns_local_project_file_and_notes_input(desktop, library):
    record = library.new_sequence(desktop, "albumin peptide", f">alb\n{PROTEIN}")
    app = _desktop("protein-analysis")
    _library_picker(app).set_value(record.item_id).run()
    app.button(key="protein_analysis_v2180_load_library").click().run()
    assert not app.exception
    assert [doc.sequence for doc in app.session_state[INPUT_DOCS_KEY]] == [PROTEIN]
    assert _inputs(app) == [record.item_id]


def test_only_the_loaded_item_counts_as_the_tools_input(desktop, library):
    first = library.new_sequence(desktop, "albumin peptide", f">alb\n{PROTEIN}")
    second = library.new_sequence(desktop, "signal peptide", ">sig\nMKKLLPTAAAGLLLLAAQPAMA")
    app = _desktop("protein-analysis", first.item_id)
    _library_picker(app).set_value(second.item_id).run()
    assert not app.exception
    assert _inputs(app) == [first.item_id]
    app.button(key="protein_analysis_v2180_load_library").click().run()
    assert not app.exception
    assert _inputs(app) == [second.item_id]


def test_shared_input_takes_items_up_to_the_genome_limit(desktop, library):
    # On the web any tool's shared input takes 25 MB once "Genome" is chosen.
    big = library.root / desktop / "big.fasta"
    big.write_text(">big\n" + "ACGT" * (2 * 2**20 // 4) + "\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{desktop}/big.fasta")
    app = _desktop("orf-finder")
    _library_picker(app).set_value(record.item_id).run()
    app.button(key="orf_finder_v2139_load_library").click().run()
    assert not app.exception
    assert not app.error
    assert len(app.session_state[INPUT_DOCS_KEY][0].sequence) == 2 * 2**20


def test_workflow_picker_starts_with_the_item_the_tool_was_opened_with(
    desktop, library, write_genbank
):
    write_genbank(library.root / desktop / "pEGFP.gb", EGFP * 3, topology="circular")
    library.scan()
    record = library.index.by_path(f"{desktop}/pEGFP.gb")
    app = _desktop("sequenced-construct-validation", record.item_id)
    assert not app.exception
    picker = next(
        box
        for box in app.selectbox
        if box.label == "Choose expected annotated cloned vector from library"
    )
    assert picker.value == record.item_id


def test_the_handed_item_fills_only_the_first_picker_that_takes_it(desktop, library):
    (library.root / desktop / "EGFP.fasta").write_text(f">EGFP\n{EGFP}\n", encoding="utf-8")
    library.scan()
    record = library.index.by_path(f"{desktop}/EGFP.fasta")
    app = _desktop("primer-design", record.item_id)
    assert not app.exception
    pickers = [box for box in app.selectbox if "from library" in str(box.label)]
    assert len(pickers) >= 2
    assert [box.value for box in pickers] == [record.item_id] + [None] * (len(pickers) - 1)


def test_download_button_relabelled_and_writes_pending_with_inputs(desktop, library):
    record = library.new_sequence(desktop, "albumin peptide", f">alb\n{PROTEIN}")
    app = _desktop("protein-analysis", record.item_id)
    app.button(key="run_protein_analysis_v2180").click().run()
    assert not app.exception
    labels = [button.label for button in app.button]
    assert "Save protein sequence analysis report as PDF to library" in labels
    assert app.get("download_button") == []
    save = next(
        b for b in app.button if b.label == "Save expression regions and hosts as CSV to library"
    )
    save.click().run()
    assert not app.exception
    (result,) = bridge.list_pending(library.root)
    assert result.tool_route == "protein-analysis"
    assert result.tool_title == "Protein Sequence Analysis"
    assert result.input_ids == (record.item_id,)
    assert result.file_name.endswith(".csv")
    assert result.path.read_bytes()


def test_web_download_button_unchanged_without_env(web):
    app = AppTest.from_file(str(DIRECT_APP), default_timeout=60)
    app.session_state["direct_route_slug_v2180"] = "protein-analysis"
    app.run()
    app.text_area(key="protein_analysis_v2180_paste_text").set_value(PROTEIN)
    app.button(key="protein_analysis_v2180_load_paste").click().run()
    app.button(key="run_protein_analysis_v2180").click().run()
    assert [item.label for item in app.get("download_button")][:2] == [
        # The provenance record for section 4's properties comes first on the
        # page; the CSV this test is about is unchanged behind it.
        "Download provenance record (JSON)",
        "Download expression regions and hosts as CSV",
    ]
