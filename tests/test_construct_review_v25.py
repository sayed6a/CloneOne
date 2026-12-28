from cloneone.legacy.cloning_tools import ConstructResult, edit_replace
from cloneone.legacy.construct_review_tools import (
    apply_window_edit,
    features_near_locus,
    translation_window,
    window_bounds,
)
from cloneone.legacy.visualization import linear_map_svg, plasmid_svg, sequence_window_html


def _construct():
    seq = "A" * 100 + "ATG" + "GCT" * 40 + "TAA" + "C" * 100
    features = [
        {
            "type": "CDS",
            "start": 100,
            "end": 226,
            "strand": 1,
            "label": "desired gene",
            "parts": [{"start": 100, "end": 226, "strand": 1}],
        },
        {
            "type": "CDS",
            "start": 20,
            "end": 80,
            "strand": -1,
            "label": "Kan resistance",
            "parts": [{"start": 20, "end": 80, "strand": -1}],
        },
    ]
    return ConstructResult(True, "demo", seq, seq[100:226], 100, 226, [], features, {})


def test_window_bounds_remains_inside_construct():
    assert window_bounds(1000, 1, 180) == (0, 180)
    assert window_bounds(1000, 1000, 180) == (820, 1000)
    s, e = window_bounds(1000, 500, 180)
    assert e - s == 180 and s < 499 < e


def test_translation_window_reports_start_and_stop_coordinates():
    seq = "AAAATGGCTGCTTAACCC"
    out = translation_window(seq, 0, len(seq), 0)
    assert any(x["kind"] == "start" and x["position"] == 4 for x in out["signals"])
    assert any(x["kind"] == "stop" and x["position"] == 13 for x in out["signals"])


def test_features_at_locus_respects_feature_parts():
    cr = _construct()
    names = [f["label"] for f in features_near_locus(cr.features, 30)]
    assert names == ["Kan resistance"]


def test_minimal_window_edit_preserves_and_shifts_annotated_features():
    cr = _construct()
    old = cr.sequence[110:130]
    new = old[:8] + "GGA" + old[8:]
    updated, ops = apply_window_edit(cr, 110, old, new, edit_replace)
    gene = next(f for f in updated.features if f["label"] == "desired gene")
    assert len(updated.sequence) == len(cr.sequence) + 3
    assert gene["end"] == 229
    assert gene["parts"][0]["end"] == 229
    assert ops and ops[0]["delta"] == 3


def test_construct_map_svg_contains_labels_and_directional_polygons():
    cr = _construct()
    svg = plasmid_svg(len(cr.sequence), cr.left_junction, cr.right_junction, cr.features)
    assert "Kan resistance" in svg
    assert "desired gene" in svg
    assert "polygon" in svg
    linear = linear_map_svg(
        len(cr.sequence),
        cr.left_junction,
        cr.right_junction,
        features=cr.features,
        viewport_start=90,
        viewport_end=180,
    )
    assert "Kan resistance" in linear
    assert "desired gene" in linear
    assert "rect" in linear


def test_sequence_window_highlights_all_three_bases_of_start_codon():
    page = sequence_window_html(
        "ATGGCT", 0, 6, [{"position": 1, "codon": "ATG", "aa": "M", "kind": "start"}]
    )
    assert page.count("background:#D9EAD3") == 3
