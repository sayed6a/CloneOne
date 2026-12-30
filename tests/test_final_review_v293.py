from pathlib import Path

from cloneone.legacy.cloning_tools import ConstructResult
from cloneone.legacy.final_review_tools import (
    goi_annotation_feature,
    metadata_auto_annotations,
    suggested_gene_name,
)
from cloneone.legacy.visualization import linear_map_svg


def test_suggested_gene_name_prefers_gene_metadata_then_record_name():
    record = {
        "name": "fallback_record",
        "features": [{
            "type": "CDS", "label": "fliC", "qualifiers": {"gene": ["fliC"]}
        }],
    }
    assert suggested_gene_name(record) == "fliC"
    assert suggested_gene_name({"name": "myGene", "features": []}) == "myGene"
    assert suggested_gene_name({"name": "sequence", "features": []}) == ""


def test_default_goi_annotation_uses_known_ligation_boundaries_and_name():
    cr = ConstructResult(True, "ok", "A" * 1000, "A" * 200, 400, 600, [], [], {"goi_name": "fliC"})
    feature = goi_annotation_feature(cr, "fliC")
    assert feature["start"] == 400
    assert feature["end"] == 600
    assert feature["label"] == "fliC"
    assert feature["type"] == "misc_feature"
    assert "CDS identity and genetic code were not supplied" in feature["qualifiers"]["note"][0]
    merged = metadata_auto_annotations(cr, "fliC")
    assert any(f["label"] == "fliC" for f in merged)


def test_linear_map_uses_collision_aware_label_lanes():
    features = [
        {"type": "CDS", "start": 100, "end": 500, "strand": 1, "label": "fliC_insert"},
        {"type": "promoter", "start": 200, "end": 260, "strand": 1, "label": "T7_promoter"},
        {"type": "CDS", "start": 300, "end": 700, "strand": -1, "label": "kanamycin_resistance"},
    ]
    svg = linear_map_svg(1000, features=features)
    assert "fliC_insert" in svg
    assert "T7_promoter" in svg
    assert "kanamycin_resistance" in svg
    assert 'y="18"' in svg or 'y="31"' in svg or 'y="44"' in svg
    assert 'stroke="#9AA3AD"' in svg


def test_v293_workbench_requires_goi_name_and_no_prokka_ui():
    root = Path(__file__).resolve().parents[1]
    source = (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert '"GOI / gene name"' in source
    assert '"GOI / insert name"' in source
    assert 'initialize_review_state(review' in source
    assert 'Prokka annotation' not in source


def test_restriction_ligation_retains_and_reorients_vector_metadata_features():
    from cloneone.legacy.cloning_workflow_tools import (
        digest_restriction_plan,
        ligate_selected_restriction_fragment,
        prepare_insert_with_restriction_sites,
    )
    from cloneone.legacy.enzyme_data import ENZYMES

    vector = ENZYMES["NdeI"]["site"] + "G" * 500 + ENZYMES["XhoI"]["site"] + "T" * 20
    feature = {
        "type": "rep_origin", "start": 100, "end": 180, "strand": 1, "label": "ori",
        "parts": [{"start": 100, "end": 180, "strand": 1}], "qualifiers": {"label": ["ori"]},
    }
    goi = "ATG" + "GAA" * 25 + "TAA"
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [feature])
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success
    assert any(f.get("label") == "ori" for f in result.features)
    ori = next(f for f in result.features if f.get("label") == "ori")
    assert 0 <= ori["start"] < ori["end"] <= result.left_junction
