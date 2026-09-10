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
    assert "GOI already begins with ATG. Selecting ATG as start will not add a second ATG." in source
    assert "Strong optimization makes the largest synonymous change set" in source


def test_final_review_uses_vertical_steps_and_separate_primer_page():
    source=_source()
    assert '"review_analysis_section_v210"' in source
    for token in [
        '"1. Translate cloned vector and verify"',
        '"2. Annotate final vector"',
        'TAB_PRIMERS="Suggested Cloning Primers"',
    ]:
        assert token in source
    assert "border-radius: 8px" in source
    assert "border-radius:14px" not in source


def test_v210_annotation_callbacks_return_to_annotation_section():
    source=_source()
    assert '"Annotate final Vector":"annotate"' in source
    assert 'st.session_state["review_analysis_section_v210"]' in source
