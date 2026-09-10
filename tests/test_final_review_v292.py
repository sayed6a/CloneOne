from pathlib import Path

from enzyme_data import ENZYMES
from cloning_workflow_tools import (
    prepare_insert_with_restriction_sites,
    digest_restriction_plan,
    restriction_rough_circle_svg,
)


def _workbench_source():
    root = Path(__file__).resolve().parents[1]
    return (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")


def test_final_review_prioritizes_only_explicitly_transferred_clone_source():
    source = _workbench_source()
    assert 'transferred=bool(' in source
    assert '(cr.metadata or {}).get("review_source")=="newly_cloned_ligated_vector"' in source
    assert 'if transferred:' in source
    assert 'Upload and paste controls are hidden to preserve continuity.' in source
    assert 'Another plasmid / clone' not in source
    assert 'Use previous cloning / ligation result' not in source
    assert '_send_current_clone_to_final_review' in source
    assert 'on_click=_send_current_clone_to_final_review' in source


def test_final_review_steps_are_vertical_and_primers_are_a_main_workflow_item():
    source = _workbench_source()
    assert '"review_analysis_section_v210"' in source
    for label in ['Translate cloned vector and verify', 'Annotate final vector']:
        assert label in source
    assert 'TAB_PRIMERS="Suggested Cloning Primers"' in source
    assert 'elif active_workflow_tab==TAB_PRIMERS:' in source
    assert 'render_suggested_cloning_primers(' in source
    assert '## Final output files' in source
    assert '1 · Imported clone / plasmid' not in source
    assert 'Input cloned construct / plasmid' in source


def test_annotation_uses_manual_and_metadata_auto_annotation_without_prokka():
    source = _workbench_source()
    assert '"review_annotation_section_v210"' in source
    assert '("manual","Manual annotation")' in source
    assert '("auto","Auto annotate from source metadata")' in source
    assert 'Apply source metadata + GOI annotation' in source
    assert 'GOI / gene name' in source
    assert 'Prokka executable' not in source
    assert 'Run Prokka annotation on current DNA' not in source
    assert '_stay_in_final_review("Annotate final Vector")' in source
    assert 'st.session_state["review_analysis_section_v210"]' in source


def test_rough_circle_markers_follow_actual_goi_arc_boundaries():
    goi = "ATG" + "GAA" * 25 + "TAA"
    vector = "A" * 80 + ENZYMES["NdeI"]["site"] + "G" * 240 + ENZYMES["XhoI"]["site"] + "T" * 300
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    svg = restriction_rough_circle_svg(digest, digest.recommended_fragment_id)
    assert "actual vector–GOI arc boundaries" in svg
    assert "NdeI" in svg
    assert "XhoI" in svg
    assert 'x1="372" y1="174"' not in svg
