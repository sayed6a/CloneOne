import math
from pathlib import Path

import pytest

from cloneone.legacy.final_review_tools import (
    _centered_stroke_box,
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
    source = (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert 'TAB_EXPRESSION="GOI Optimization Tool"' in source
    assert 'TAB_INPUTS="GOI Cloning Tool"' in source
    assert 'TAB_CONSTRUCT="Final Construct Validation"' in source
    assert 'TAB_PRIMERS="Suggested Cloning Primers"' in source
    assert 'GOI optimization for expression' in source
    assert 'st.markdown("### Input your GOI")' in source
    assert 'st.markdown("### Add Tags")' in source
    assert 'st.markdown("### Optimize Codons")' in source
    assert 'type=SEQUENCE_UPLOAD_EXTENSIONS' in source
    assert '"Start new analysis"' not in source
    assert '"Reset GOI Optimization Tool"' in source
    assert '"Reset GOI Cloning Tool"' in source
    assert '"Reset Final Construct Validation"' in source
    panel = (root / "cloneone/ui/final_construct_validation.py").read_text(encoding="utf-8")
    assert "Update Translation" in panel


def test_final_review_construct_keeps_uploaded_record_metadata():
    record={
        "name":"pMeta","record_id":"PMETA.1","record_name":"pMeta",
        "description":"annotated plasmid","sequence":"ATGC"*100,"topology":"circular",
        "format":"GenBank","source_filename":"pMeta.gb","features":[],
        "annotations":{"organism":"synthetic construct","date":"25-AUG-2026"},
        "dbxrefs":["Project:demo"],
    }
    cr=construct_from_record(record)
    assert cr.metadata["source_record_id"]=="PMETA.1"
    assert cr.metadata["source_description"]=="annotated plasmid"
    assert cr.metadata["source_annotations"]["organism"]=="synthetic construct"
    assert cr.metadata["source_dbxrefs"]==["Project:demo"]


def test_circular_map_uses_directional_feature_tags_and_omits_source_ring():
    features=[
        {"type":"CDS","start":100,"end":650,"strand":1,"label":"forward_feature"},
        {"type":"CDS","start":700,"end":1150,"strand":-1,"label":"reverse_feature"},
        {"type":"source","start":0,"end":2000,"strand":1,"label":"synthetic construct"},
    ]
    svg=annotated_plasmid_svg(2000,features,"strand test")
    assert "forward_feature" in svg and "reverse_feature" in svg
    assert 'data-kind="feature-arrow"' in svg
    assert 'data-feature-count="2"' in svg
    # Whole-plasmid source metadata stays out of the feature ring to avoid obscuring useful annotations.
    assert "synthetic construct" not in svg


def test_pillow_feature_arc_is_centered_on_same_radius_as_label_track():
    cx = 380.0
    cy = 310.0
    radius = 165.0
    stroke_width = 11
    box = _centered_stroke_box(cx, cy, radius, stroke_width)
    visible_outer_radius = (box[2] - box[0]) / 2
    visible_inner_radius = visible_outer_radius - stroke_width
    assert math.isclose((visible_outer_radius + visible_inner_radius) / 2, radius, abs_tol=0.5)
