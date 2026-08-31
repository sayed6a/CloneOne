from enzyme_data import ENZYMES
from cloning_workflow_tools import (
    prepare_insert_with_restriction_sites,
    digest_restriction_plan,
    selected_fragment_ligation_check,
    ligate_selected_restriction_fragment,
    restriction_digest_svg,
    restriction_rough_circle_svg,
)


def _goi():
    return "ATG" + "GAA" * 25 + "TAA"


def test_large_backbone_with_left_to_right_site_order_is_reoriented_not_rejected():
    # NdeI -> long backbone path -> XhoI. The largest physical fragment therefore
    # has stored start=NdeI/end=XhoI, the exact case that previously triggered the
    # false XhoI-vs-NdeI-style directional mismatch.
    vector = ENZYMES["NdeI"]["site"] + "G" * 500 + ENZYMES["XhoI"]["site"] + "T" * 20
    prepared = prepare_insert_with_restriction_sites(_goi(), "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    assert digest.success
    chosen = next(f for f in digest.vector_fragments if f["id"] == digest.recommended_fragment_id)
    assert chosen["start_enzyme"] == "NdeI"
    assert chosen["end_enzyme"] == "XhoI"
    ok, messages = selected_fragment_ligation_check(digest, chosen["id"])
    assert ok
    assert messages == []

    result = ligate_selected_restriction_fragment(digest, chosen["id"])
    assert result.success
    assert result.metadata["backbone_sequence_orientation"] == "reverse-complement"
    assert any("NdeI vector end ↔ NdeI GOI end" in note for note in result.notes)
    assert any("XhoI GOI end ↔ XhoI vector end" in note for note in result.notes)


def test_ligation_graphic_uses_double_stranded_junctions_not_pulsing_circle_markers():
    vector = "A" * 60 + ENZYMES["NdeI"]["site"] + "G" * 180 + ENZYMES["XhoI"]["site"] + "T" * 320
    prepared = prepare_insert_with_restriction_sites(_goi(), "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    svg = restriction_digest_svg(digest, digest.recommended_fragment_id, "ligation")
    assert "Ligation junction model" in svg
    assert "double-stranded DNA" in svg
    assert "5&#x27; overhang" in svg or "5' overhang" in svg
    assert "Left pair: NdeI ↔ NdeI" in svg
    assert "Right pair: XhoI ↔ XhoI" in svg
    assert "pulse" not in svg
    assert "Rough circular ligation" not in svg

    circle = restriction_rough_circle_svg(digest, digest.recommended_fragment_id)
    assert "secondary overview" in circle
    assert "<circle" in circle
