from pathlib import Path

from cloneone.legacy.cloning_workflow_tools import (
    digest_restriction_plan,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    restriction_digest_svg,
    selected_fragment_ligation_check,
    validate_restriction_plan,
    verify_prepared_restriction_plan,
)
from cloneone.legacy.enzyme_data import ENZYMES, conventional_site_addition_names
from cloneone.legacy.restriction_tools import commercial_site_scan
from cloneone.legacy.sequence_utils import parse_sequence_upload


class Upload:
    def __init__(self, name, data):
        self.name = name
        self._data = data

    def getvalue(self):
        return self._data


def _circular_vector():
    # Unique NcoI and XhoI sites in a circular plasmid-like sequence.
    return "A" * 60 + ENZYMES["NcoI"]["site"] + "G" * 180 + ENZYMES["XhoI"]["site"] + "T" * 320


def _goi():
    return "ATG" + "GAA" * 30 + "TAA"


def test_commercial_registry_is_comprehensive_and_contains_sali():
    assert len(ENZYMES) > 500
    assert "SalI" in ENZYMES
    assert ENZYMES["SalI"]["site"] == "GTCGAC"
    assert ENZYMES["SalI"]["simple_site_addition"] is True
    assert "SalI" in conventional_site_addition_names()


def test_commercial_scan_detects_sali_in_sequence():
    rows = commercial_site_scan("AAAAAGTCGACAAAAA", circular=False)
    sali = [r for r in rows if r["enzyme"] == "SalI"]
    assert sali and sali[0]["count"] == 1


def test_second_verification_requires_sites_in_vector_and_new_goi():
    vector = _circular_vector()
    prepared = prepare_insert_with_restriction_sites(_goi(), "NcoI", "XhoI", "double", "GGTGGT", "AGCACC")
    check = verify_prepared_restriction_plan(vector, prepared, "NcoI", "XhoI", "double", True)
    assert check.valid
    assert check.vector_counts == {"NcoI": 1, "XhoI": 1}
    assert check.prepared_counts == {"NcoI": 1, "XhoI": 1}


def test_double_digest_lists_both_physical_vector_fragments_and_recommends_ligatable_backbone():
    vector = _circular_vector()
    prepared = prepare_insert_with_restriction_sites(_goi(), "NcoI", "XhoI", "double")
    # Put an ori annotation deliberately on the shorter fragment. Both physical
    # dsDNA fragments carry one NcoI and one XhoI end and can be represented in
    # either sequence orientation, so backbone evidence should choose the fragment.
    features = [{"type": "rep_origin", "start": 90, "end": 150, "strand": 1, "label": "ori"}]
    digest = digest_restriction_plan(vector, prepared, "NcoI", "XhoI", "double", True, features)
    assert digest.success
    assert len(digest.vector_fragments) == 2
    recommended = next(f for f in digest.vector_fragments if f["id"] == digest.recommended_fragment_id)
    ok, _ = selected_fragment_ligation_check(digest, recommended["id"])
    assert ok
    assert recommended["ori_hits"]
    alternative = next(f for f in digest.vector_fragments if f["id"] != recommended["id"])
    alt_ok, _ = selected_fragment_ligation_check(digest, alternative["id"])
    assert alt_ok


def test_rough_ligation_is_unannotated_and_download_ready_sequence():
    vector = _circular_vector()
    prepared = prepare_insert_with_restriction_sites(_goi(), "NcoI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NcoI", "XhoI", "double", True, [])
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success
    assert result.sequence
    assert result.features == []
    assert result.metadata["rough_unannotated"] is True


def test_txt_parser_ignores_non_sequence_prose_instead_of_converting_words_to_dna():
    upload = Upload("mixed.txt", b"name: example plasmid\nsequence: ACGTACGTACGT\nlength: 12 bp\n")
    records = parse_sequence_upload(upload)
    assert len(records) == 1
    assert records[0]["sequence"] == "ACGTACGTACGT"
    assert "parse_warning" in records[0]


def test_v281_ui_uses_vertical_steps_with_inline_outputs_and_confirmed_digest_handoff():
    root = Path(__file__).resolve().parents[1]
    source = (root / "cloneone" / "ui" / "workbench.py").read_text(encoding="utf-8")
    assert 'restriction_step=_mouse_choice("",steps,"restriction_step_v28"' in source
    assert 'st.tabs(["Prepare GOI","Output"])' not in source
    assert 'st.tabs(["Digest & choose backbone","Output"])' not in source
    assert 'st.tabs(["Ligation model","Output"])' not in source
    assert '#### Output — Prepared GOI' in source
    assert '#### Output — Digested sequences' in source
    assert '#### Output — Rough cloned vector' in source
    assert 'restriction_ligation_input_v281' in source
    assert '_confirm_digest_for_ligation' in source
    assert 'Confirm digest & continue → Ligation & clone' in source
    assert 'Download prepared GOI (.fasta)' in source
    assert 'Download selected digest fragments (.fasta)' in source
    assert 'Download cloned vector (.fasta)' in source
    assert 'Blue = vector backbone; green = GOI.' in source


def test_v281_digest_svg_aligns_matching_double_digest_sites_vertically():
    vector = _circular_vector()
    prepared = prepare_insert_with_restriction_sites(_goi(), "NcoI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NcoI", "XhoI", "double", True, [])
    assert digest.success
    svg = restriction_digest_svg(digest, digest.recommended_fragment_id, "digest")
    # The ligatable backbone is displayed in ligation orientation: vector END
    # matches GOI START on the left, and GOI END matches vector START on the right.
    assert "Left pair: NcoI ↔ NcoI" in svg
    assert "Right pair: XhoI ↔ XhoI" in svg
    assert "aligned for ligation" in svg
