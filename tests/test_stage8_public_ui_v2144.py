from pathlib import Path

from streamlit.testing.v1 import AppTest

from cloneone.ui.basic_tools import _tool_key

ROOT = Path(__file__).resolve().parents[1]


def _open_crispr_tool():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(key="showcase_open_basic_v2137").click().run(timeout=30)
    return (
        app.button(
            key=f"basic_tool_nav_{_tool_key('CRISPR-Cas Guide RNA and PAM Finder')}_v2137"
        )
        .click()
        .run(timeout=30)
    )


def _load_single_candidate(app):
    app.text_area(key="crispr_guide_v2144_paste_text").input(
        "AAAAAACGTACGTACGTACGTACGTAGGAAAAA"
    ).run(timeout=30)
    app.button(key="crispr_guide_v2144_load_paste").click().run(timeout=30)
    app.button(key="crispr_guide_run_v2144").click().run(timeout=30)
    return app


def test_public_crispr_workflow_is_manual_memory_only_and_has_auditable_exports():
    app = _load_single_candidate(_open_crispr_tool())
    assert not app.exception
    assert app.subheader[0].value == "CRISPR-Cas Guide RNA and PAM Site Finder"
    assert not any("login" in button.label.lower() for button in app.button)
    assert not any("save to project" in button.label.lower() for button in app.button)
    assert any(metric.label == "Candidates" and metric.value == "1" for metric in app.metric)
    assert any(
        metric.label == "On-target score" and metric.value == "Not calculated"
        for metric in app.metric
    )
    assert app.button(key="crispr_guide_run_offtargets_v2144").disabled
    assert [button.label for button in app.get("download_button")] == [
        "All guide FASTA",
        "Guide CSV",
        "Audit JSON",
        "Expanded Excel",
        "Off-target CSV",
    ]

    selector = app.multiselect(key="crispr_guide_selected_ids_v2144")
    selector.select(selector.options[0]).run(timeout=30)
    assert not app.exception
    assert not app.button(key="crispr_guide_run_offtargets_v2144").disabled
    assert [button.label for button in app.get("download_button")] == [
        "All guide FASTA",
        "Guide CSV",
        "Audit JSON",
        "Expanded Excel",
        "Off-target CSV",
        "Selected annotated GenBank",
        "Selected map SVG",
        "Selected map PNG",
    ]

    app.button(key="crispr_guide_run_offtargets_v2144").click().run(timeout=30)
    assert not app.exception
    assert any(
        "No alternate strict-PAM site" in item.value
        for item in app.info
    )
    visible_text = " ".join(
        item.value for kind in (app.warning, app.caption, app.info) for item in kind
    )
    assert "do not guarantee cleavage" in visible_text
    assert "Bulges" in visible_text
    assert "Project Directory and server-side saving are unavailable" in visible_text


def test_crispr_reset_clears_loaded_input_and_results():
    app = _load_single_candidate(_open_crispr_tool())
    assert any(metric.label == "Candidates" for metric in app.metric)
    app.button(key="crispr_guide_reset_v2144").click().run(timeout=30)
    assert not app.exception
    assert any(item.value == "No sequence is loaded." for item in app.caption)
    assert not any(metric.label == "Candidates" for metric in app.metric)


def test_crispr_handoff_opens_mapper_with_selected_candidate_annotation():
    app = _load_single_candidate(_open_crispr_tool())
    selector = app.multiselect(key="crispr_guide_selected_ids_v2144")
    selector.select(selector.options[0]).run(timeout=30)
    app.button(key="crispr_guide_handoff_plasmid_mapper_v2144").click().run(timeout=30)
    assert not app.exception
    assert app.subheader[0].value == "Plasmid Mapper"
    assert any("1 source annotation" in item.value for item in app.caption)

