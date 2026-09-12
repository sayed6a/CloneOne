from pathlib import Path


def _source():
    root=Path(__file__).resolve().parents[1]
    return (root/"cloneone"/"ui"/"workbench.py").read_text(encoding="utf-8")


def test_sequence_entry_is_paste_first_without_paste_edit_mode_tabs():
    source=_source()
    assert "Paste / edit sequence" not in source
    assert "Input method" not in source
    assert source.count("Paste your DNA sequence here...") >= 5
    assert source.count("Upload your sequence file") >= 5


def test_scientific_blue_navigation_palette_is_used():
    source=_source()
    assert "#0065bd" in source
    assert "#3070B3" in source
    assert "background: var(--co-active,#0065bd)" in source


def test_navigation_is_text_only_without_decorative_visual_cards():
    source=_source()
    workflow=source[source.index("def _workflow_nav():"):source.index("def _section_nav",source.index("def _workflow_nav():"))]
    section=source[source.index("def _section_nav("):source.index("def _clear_state",source.index("def _section_nav("))]
    assert "icons=" not in workflow
    assert "html.escape(icon)" not in section
    assert "border-radius:14px" not in section


def test_clone_inputs_keep_one_sequence_field_and_optional_file_actions():
    source=_source()
    assert 'st.markdown("### Plasmid / Vector")' in source
    assert 'st.markdown("### Insert / GOI")' in source
    assert 'placeholder="Paste your DNA sequence here..."' in source
    assert '"Select GOI from CloneOne project"' not in source
