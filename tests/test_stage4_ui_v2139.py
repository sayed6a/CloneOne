from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _open_orf_finder():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key=f"showcase_basic_{_stable_key('ORF Finder')}_v2160").click().run(timeout=30)
    return app


def _run_known_orf(app):
    app.text_area(key="orf_finder_v2139_paste_text").input(
        "CCCATGAAACCCTAAAGG"
    ).run(timeout=30)
    app.button(key="orf_finder_v2139_load_paste").click().run(timeout=30)
    app.selectbox(key="orf_finder_sequence_class_v2139").select("Prokaryotic").run(timeout=30)
    app.button(key="run_orf_finder_v2139").click().run(timeout=30)
    return app


def test_stage4_routes_orf_finder_and_translate_before_reserved_placeholders():
    source = (ROOT / "cloneone" / "ui" / "basic_tools.py").read_text(encoding="utf-8")
    placeholder = source.index("st.subheader(active)")
    assert source.index('if active == "ORF Finder":') < placeholder
    assert source.index('if active == "Translate":') < placeholder
    assert source.count("render_orf_finder_tool()") == 1
    assert source.count("render_translate_tool()") == 1


def test_orf_finder_runs_manually_and_exposes_ranked_outputs():
    app = _open_orf_finder()
    assert not app.exception
    assert app.subheader[0].value == "ORF Finder"
    assert app.button(key="run_orf_finder_v2139").disabled

    _run_known_orf(app)

    assert not app.exception
    metrics = {(item.label, item.value) for item in app.metric}
    assert ("Frame", "+1") in metrics
    assert ("Coordinates", "4–15") in metrics
    assert ("Status", "Complete") in metrics
    assert "ATGAAACCCTAA" in [item.value for item in app.code]
    assert "MKP" not in [item.value for item in app.code]
    assert [button.label for button in app.get("download_button")] == [
        "Download ORF candidates as CSV",
        "Download selected ORF DNA as FASTA",
        "Download provenance record (JSON)",
    ]


def test_orf_selection_handoff_opens_translate_without_recalculation_drift():
    app = _run_known_orf(_open_orf_finder())
    app.button(key="orf_send_translate_v2139").click().run(timeout=30)

    assert not app.exception
    assert app.subheader[0].value == "Translate"
    assert any(
        "Review it, then click Translate" in item.value
        for item in app.success
    )
    metrics = {(item.label, item.value) for item in app.metric}
    assert ("Source frame", "+1") in metrics
    assert ("Source coordinates", "4–15") in metrics
    assert ("Length", "12 nt") in metrics
    assert "MKP" not in [item.value for item in app.code]
    assert not app.get("download_button")
    assert not app.button(key="run_translate_v2183").disabled

    app.button(key="run_translate_v2183").click().run(timeout=30)

    assert not app.exception
    assert [button.label for button in app.get("download_button")] == [
        "Download all six-frame protein sequences as CSV",
        "Download selected frame protein as FASTA",
        "Download provenance record (JSON)",
    ]

    app.button(key="translate_send_protein_analysis_v2183").click().run(timeout=30)

    assert not app.exception
    assert app.subheader[0].value == "Protein Sequence Analysis"
    assert "MKP*" in [item.value for item in app.code]
    assert any(
        "complete selected-frame protein sequence was transferred" in item.value
        for item in app.success
    )
    transferred = app.session_state["shared_sequence_documents_v2138"][0]
    assert transferred.sequence == "MKP*"
    assert transferred.annotations["source_frame"] == "+1"
    assert transferred.annotations["stop_symbol_count"] == 1
    assert not app.get("download_button")
    assert not app.button(key="run_protein_analysis_v2180").disabled

    app.button(key="run_protein_analysis_v2180").click().run(timeout=30)

    assert not app.exception
    assert app.session_state["protein_analysis_result_v2180"]["protein_length_aa"] == 3
    assert "MKP*" in [item.value for item in app.code]
