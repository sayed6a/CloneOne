from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_v210_mouse_first_navigation_removes_streamlit_tabs_and_radios():
    source=_source()
    assert "st.tabs(" not in source
    assert "st.radio(" not in source
    assert "cloneoneArrowGuard" in source
    assert "_workflow_nav()" in source
    assert "_mouse_choice(" in source


def test_v210_optimize_goi_matches_card_based_frontend_structure():
    source=_source()
    for text in [
        "GOI optimization for expression",
        "Input your GOI",
        "Select Hosts",
        "Start / Stop codons",
        "Add Tags",
        "Optimize Codons",
        "Designed / optimized expression GOI",
        "Output · Final coding sequence",
        "Protein expression profile",
        "Download GOI expression report (.zip)",
        "Send optimized GOI → GOI Cloning Tool",
    ]:
        assert text in source
    # These two messages now live in the shared expression service, so the
    # workbench page and CloneOne for Mac's GOI screen cannot drift apart.
    shared=(Path(__file__).resolve().parents[1]/"cloneone"/"services"/"expression.py").read_text(encoding="utf-8")
    assert "GOI already begins with ATG. Selecting ATG as start will not add a second ATG." in shared
    assert "Strong optimization makes the largest synonymous change set" in shared


def test_final_review_uses_shared_panel_and_separate_primer_page():
    source=_source()
    assert 'render_final_construct_validation(continue_callback=' in source
    assert 'TAB_PRIMERS="Suggested Cloning Primers"' in source
    assert "border-radius: 8px" in source
    assert "border-radius:14px" not in source


def test_annotation_handoff_keeps_review_as_active_workflow():
    source=_source()
    assert '_load_newly_cloned_vector_into_review()' in source
    assert 'st.session_state["workflow_tabs"]=TAB_CONSTRUCT' in source
