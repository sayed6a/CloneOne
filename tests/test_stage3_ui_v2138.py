from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _read(relative_path):
    return (ROOT / relative_path).read_text(encoding="utf-8")


def _open_complement_tool():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(
        key=f"showcase_basic_{_stable_key('Complement and Reverse')}_v2160"
    ).click().run(timeout=30)
    return app


def test_stage3_activates_only_complement_reverse_in_basic_tools():
    source = _read("cloneone/ui/basic_tools.py")
    active_route = source.index('if active == "Complement and Reverse":')
    placeholder = source.index("st.subheader(active)")
    assert active_route < placeholder
    assert "render_complement_reverse_tool()" in source
    assert source.count("render_complement_reverse_tool()") == 1


def test_shared_sequence_component_exposes_public_memory_only_sources():
    source = _read("cloneone/ui/sequence_input.py")
    assert '("Paste sequence", "Upload file")' in source
    assert "parse_pasted_sequences" in source
    assert "parse_uploaded_sequences" in source
    assert "parse_project_sequence" not in source
    assert "Files are processed in memory and are not saved" in source


def test_complement_tool_starts_manual_and_runs_selected_iupac_actions():
    app = _open_complement_tool()
    assert not app.exception
    assert app.subheader[0].value == "Complement and Reverse"
    assert app.multiselect(key="complement_reverse_operations_v2138").value == []
    assert app.button(key="run_complement_reverse_v2138").disabled

    app.text_area(key="complement_reverse_v2138_paste_text").input(
        "ATGCRYSWKMBDHVN"
    ).run(timeout=30)
    app.button(key="complement_reverse_v2138_load_paste").click().run(timeout=30)
    assert not app.exception
    assert [(metric.label, metric.value) for metric in app.metric[:4]] == [
        ("Molecule type", "DNA"),
        ("Length", "15"),
        ("GC content", "50.00%"),
        ("Orientation", "Unknown — no complete CDS"),
    ]

    app.multiselect(key="complement_reverse_operations_v2138").select(
        "Complement"
    ).select("Reverse complement").run(timeout=30)
    assert not app.button(key="run_complement_reverse_v2138").disabled
    app.button(key="run_complement_reverse_v2138").click().run(timeout=30)

    assert not app.exception
    code_values = [element.value for element in app.code]
    assert "TACGYRSWMKVHDBN" in code_values
    assert "NBDHVKMWSRYGCAT" in code_values
    assert [button.label for button in app.get("download_button")] == [
        "Download complement sequence as FASTA",
        "Download reverse complement sequence as FASTA",
        "Download provenance record (JSON)",
    ]
