from pathlib import Path

import pytest

from final_review_tools import (
    annotated_plasmid_raster,
    annotated_plasmid_svg,
    apply_review_edit,
    construct_from_record,
    normalize_strict_dna,
    six_frame_translations,
)


def test_final_review_strict_editor_accepts_only_atgc():
    assert normalize_strict_dna("atg cct\nTAA") == "ATGCCTTAA"
    with pytest.raises(ValueError):
        normalize_strict_dna("ATGNCCT")
    with pytest.raises(ValueError):
        normalize_strict_dna("ATG-CCT")


def test_six_frame_translation_contains_forward_and_reverse_frames():
    frames = six_frame_translations("ATGGCTGCTTAA")
    assert set(frames) == {"+1", "+2", "+3", "-1", "-2", "-3"}
    assert frames["+1"].startswith("MAA")


def test_uploaded_record_becomes_independent_review_construct():
    record = {
        "name": "demo",
        "sequence": "ATGGCTTAA",
        "topology": "circular",
        "format": "GenBank",
        "source_filename": "demo.gb",
        "features": [{"type": "CDS", "start": 0, "end": 9, "strand": 1, "label": "demo_cds"}],
    }
    cr = construct_from_record(record)
    assert cr.success
    assert cr.sequence == "ATGGCTTAA"
    assert cr.left_junction is None
    assert cr.metadata["topology"] == "circular"
    assert cr.features[0]["label"] == "demo_cds"


def test_final_review_edit_works_for_uploaded_plasmid_without_clone_junctions():
    record = {"sequence": "ATGGCTTAA", "features": [], "topology": "circular"}
    cr = construct_from_record(record)
    updated = apply_review_edit(cr, 3, 6, "AAA")
    assert updated.sequence == "ATGAAATAA"
    assert updated.left_junction is None
    assert updated.right_junction is None


def test_annotated_plasmid_map_exports_svg_and_png():
    features = [
        {"type": "CDS", "start": 100, "end": 500, "strand": 1, "label": "GOI"},
        {"type": "rep_origin", "start": 800, "end": 1100, "strand": -1, "label": "ori"},
    ]
    svg = annotated_plasmid_svg(2000, features, "demo plasmid")
    assert "demo plasmid" in svg
    assert "GOI" in svg
    assert "ori" in svg
    png = annotated_plasmid_raster(2000, features, "demo plasmid", "PNG", 300)
    assert png.startswith(b"\x89PNG\r\n\x1a\n")


def test_v29_workflow_labels_upload_and_resets_are_present():
    root = Path(__file__).resolve().parents[1]
    source = (root / "cloneone" / "ui" / "workbench.py").read_text()
    assert 'TAB_EXPRESSION="Optimize GOI"' in source
    assert 'TAB_INPUTS="Clone your GOI"' in source
    assert 'TAB_CONSTRUCT="Final Cloned Annotation and Review"' in source
    assert 'st.subheader("GOI Optimization for Expression")' in source
    assert 'st.markdown("## Input your GOI")' in source
    assert 'st.markdown("### Add Tags")' in source
    assert 'st.markdown("### Optimized Codons")' in source
    assert 'type=SEQUENCE_UPLOAD_EXTENSIONS' in source
    assert '"Start new analysis"' in source
    assert '"Reset Optimize GOI"' in source
    assert '"Reset Clone your GOI"' in source
    assert '"Reset final review"' in source
    assert '"Update translation"' in source
