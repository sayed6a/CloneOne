"""The editable construct: coordinates, the origin, history and the checks.

These tests hold no Qt. What they are about is arithmetic that has to be right
whatever draws it: where an annotation lands after an insertion, what happens
to a feature that crosses the origin when the origin moves, and whether a
coding sequence still reads as one after an edit.
"""

from __future__ import annotations

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.services.sequence_model import (
    SequenceModel,
    clean_bases,
    reverse_complement,
    translate,
)

# A plasmid built so that every number in it can be checked by hand. Its
# marker runs over the origin the way AmpR does in a real vector, so it is
# held as two parts, and both coding features are whole ORFs: anything the
# checks complain about is therefore something a test did.
MARKER = "ATG" + "GTGCAACGT" * 10 + "TAA"  # 96 bp, reads M (VQR)x10 stop
PROMOTER = "TTGACAATTAATCATCGGCTCGTATAATGTGTGGA"  # 35 bp
CDS = "ATG" + "AAACCCGGGACT" * 24 + "TAA"  # 294 bp, reads M (KPGT)x24 stop
SITES = "GAATTCGGATCC"  # EcoRI then BamHI
# 800 bp of filler, carrying the two sites once each way round.
FILLER = "ACGT" * 100 + SITES + "ACGT" * 94 + SITES.translate(str.maketrans("ACGT", "TGCA"))[::-1]

HEAD = MARKER[60:]  # 36 bp: the end of the marker, before the origin
TAIL = MARKER[:60]  # 60 bp: its beginning, at the end of the plasmid
SEQUENCE = HEAD + PROMOTER + CDS + FILLER + TAIL
LENGTH = len(SEQUENCE)  # 1,225 bp

PROMOTER_AT = (36, 71)
GENE_AT = (71, 365)
MARKER_PARTS = [{"start": 1165, "end": LENGTH}, {"start": 0, "end": 36}]


def plasmid() -> SequenceDocument:
    """A 1,225 bp circular construct with four annotations, one of them wrapped."""

    features = [
        {"type": "promoter", "label": "lac promoter", "start": 36, "end": 71, "strand": 1},
        {"type": "CDS", "label": "test gene", "start": 71, "end": 365, "strand": 1},
        {"type": "misc_feature", "label": "His tag", "start": 71, "end": 95, "strand": 1},
        {
            "type": "CDS",
            "label": "AmpR",
            "start": 1165,
            "end": 36,
            "strand": 1,
            "parts": list(MARKER_PARTS),
        },
        {"type": "source", "label": "whole plasmid", "start": 0, "end": LENGTH, "strand": 1},
    ]
    return SequenceDocument(
        name="pTEST",
        sequence=SEQUENCE,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        features=features,
    )


@pytest.fixture
def model() -> SequenceModel:
    return SequenceModel(plasmid())


def index_of(model: SequenceModel, label: str) -> int:
    for index, feature in enumerate(model.features):
        if feature.get("label") == label:
            return index
    raise AssertionError(f"{label} is not annotated on this construct")


# -- what is read in --------------------------------------------------------


def test_the_source_feature_is_not_an_annotation(model):
    assert [feature["label"] for feature in model.features] == [
        "lac promoter",
        "test gene",
        "His tag",
        "AmpR",
    ]


def test_the_wrapped_marker_keeps_both_of_its_parts(model):
    marker = model.features[index_of(model, "AmpR")]
    assert marker["parts"] == MARKER_PARTS


def test_the_construct_is_as_long_as_the_sequence_read_in(model):
    assert model.length == LENGTH == 1225
    assert model.is_circular
    assert not model.is_modified


# -- inserting --------------------------------------------------------------


def test_inserting_ten_bases_makes_the_plasmid_ten_longer(model):
    assert model.insert(500, "ACGTACGTAC") == 10
    assert model.length == LENGTH + 10


def test_a_feature_after_the_insertion_moves_along_by_it(model):
    model.insert(0, "ACGTACGTAC")
    gene = model.features[index_of(model, "test gene")]
    assert (gene["start"], gene["end"]) == (81, 375)


def test_a_feature_the_insertion_lands_inside_grows_by_it(model):
    gene = model.features[index_of(model, "test gene")]
    start, end = gene["start"], gene["end"]
    model.insert(start + 30, "ACGTACGTAC")
    gene = model.features[index_of(model, "test gene")]
    assert (gene["start"], gene["end"]) == (start, end + 10)


def test_a_feature_that_ends_where_the_insertion_begins_does_not_move(model):
    promoter = model.features[index_of(model, "lac promoter")]
    model.insert(promoter["end"], "ACGTACGTAC")
    promoter = model.features[index_of(model, "lac promoter")]
    assert (promoter["start"], promoter["end"]) == PROMOTER_AT


def test_pasted_sequence_keeps_only_its_bases(model):
    assert model.insert(0, ">record 1\nacgt 12 acgt\n") == 8
    assert model.sequence[:8] == "ACGTACGT"


def test_nothing_is_recorded_when_there_are_no_bases_to_insert(model):
    assert model.insert(10, "123 456") == 0
    assert not model.can_undo


# -- deleting ---------------------------------------------------------------


def test_deleting_five_bases_makes_the_plasmid_five_shorter(model):
    assert model.delete(500, 505) == 5
    assert model.length == LENGTH - 5


def test_a_deletion_inside_a_feature_shortens_it(model):
    gene = model.features[index_of(model, "test gene")]
    start, end = gene["start"], gene["end"]
    model.delete(start + 10, start + 15)
    gene = model.features[index_of(model, "test gene")]
    assert (gene["start"], gene["end"]) == (start, end - 5)


def test_a_feature_deleted_outright_stops_being_annotated(model):
    promoter = model.features[index_of(model, "lac promoter")]
    model.delete(promoter["start"], promoter["end"])
    assert [feature["label"] for feature in model.features] == [
        "test gene",
        "His tag",
        "AmpR",
    ]


def test_deleting_one_part_of_a_wrapped_feature_leaves_the_other(model):
    model.delete(0, 40)
    marker = model.features[index_of(model, "AmpR")]
    assert marker["parts"] == [{"start": 1125, "end": 1185}]


def test_a_deletion_given_backwards_is_read_the_right_way_round(model):
    assert model.delete(505, 500) == 5
    assert model.length == LENGTH - 5


# -- replacing --------------------------------------------------------------


def test_replacing_bases_changes_the_sequence_and_the_length(model):
    model.replace(500, 505, "TTTTTTTTTT")
    assert model.length == LENGTH + 5
    assert model.sequence[500:510] == "TTTTTTTTTT"


def test_a_replacement_is_one_edit_to_undo(model):
    before = model.sequence
    model.replace(500, 505, "TTTTTTTTTT")
    assert model.undo() is True
    assert model.sequence == before
    assert model.can_undo is False


# -- the origin -------------------------------------------------------------


def test_moving_the_origin_turns_the_sequence_without_changing_it(model):
    before = model.sequence
    model.set_origin(100)
    assert model.length == len(before)
    assert model.sequence == before[100:] + before[:100]
    assert sorted(model.sequence) == sorted(before)


def test_moving_the_origin_joins_a_feature_that_crossed_it(model):
    model.set_origin(1165)  # the marker's own start
    marker = model.features[index_of(model, "AmpR")]
    assert marker["parts"] == [{"start": 0, "end": 96}]


def test_a_feature_pushed_over_the_new_origin_is_split_in_two(model):
    model.set_origin(100)
    gene = model.features[index_of(model, "test gene")]
    assert gene["parts"] == [{"start": 1196, "end": LENGTH}, {"start": 0, "end": 265}]


def test_the_bases_of_a_feature_survive_the_origin_moving(model):
    index = index_of(model, "AmpR")
    before = model.feature_sequence(index)
    model.set_origin(777)
    assert model.feature_sequence(index_of(model, "AmpR")) == before


def test_the_offset_from_the_record_is_reported(model):
    model.set_origin(100)
    model.set_origin(50)
    assert model.origin_offset == 150
    assert "origin moved 150 bp" in model.summary()


def test_a_linear_record_has_no_origin_to_move():
    document = plasmid()
    document.topology = "linear"
    with pytest.raises(ValueError, match="circular"):
        SequenceModel(document).set_origin(10)


# -- annotations ------------------------------------------------------------


def test_a_region_can_be_turned_into_an_annotation(model):
    index = model.add_feature(600, 660, label="my insert", type="misc_feature", strand=-1)
    feature = model.features[index]
    assert (feature["start"], feature["end"], feature["strand"]) == (600, 660, -1)
    assert feature["qualifiers"]["label"] == ["my insert"]


def test_an_annotation_needs_at_least_one_base(model):
    with pytest.raises(ValueError, match="one base"):
        model.add_feature(600, 600, label="nothing")


def test_an_annotation_can_be_renamed_recoloured_and_moved(model):
    index = index_of(model, "lac promoter")
    model.update_feature(index, label="T7 promoter", colour="#123456", start=10, end=50)
    feature = model.features[index]
    assert feature["label"] == "T7 promoter"
    assert feature["colour"] == "#123456"
    assert (feature["start"], feature["end"]) == (10, 50)
    assert feature["parts"] == [{"start": 10, "end": 50}]


def test_a_deleted_annotation_is_gone_from_the_record(model):
    model.remove_feature(index_of(model, "lac promoter"))
    assert "lac promoter" not in [feature["label"] for feature in model.features]


def test_a_reverse_feature_reads_on_its_own_strand(model):
    index = model.add_feature(*PROMOTER_AT, label="reverse promoter", strand=-1)
    assert model.feature_sequence(index) == reverse_complement(PROMOTER)


def test_what_covers_a_base_is_listed_innermost_first(model):
    hits = model.features_at(80)
    assert [model.features[index]["label"] for index in hits] == ["His tag", "test gene"]


# -- reading it -------------------------------------------------------------


def test_the_coding_feature_translates_to_its_protein(model):
    protein = translate(model.feature_sequence(index_of(model, "test gene")))
    assert protein.startswith("MKPGT")
    assert protein.endswith("*")
    assert protein.count("*") == 1


def test_all_six_reading_frames_are_offered(model):
    rows = model.six_frames()
    assert [row["frame"] for row in rows] == ["+1", "+2", "+3", "-1", "-2", "-3"]
    assert all(row["protein"] for row in rows)


def test_a_frame_says_where_its_first_codon_begins(model):
    rows = model.six_frames(start=GENE_AT[0], end=GENE_AT[1])
    forward = next(row for row in rows if row["frame"] == "+1")
    assert forward["offset"] == 71
    assert forward["protein"] == translate(CDS)


def test_a_motif_is_found_on_both_strands(model):
    hits = model.find(SITES)
    assert [hit["start"] for hit in hits] == [765, 1153]
    assert {hit["strand"] for hit in hits} == {1, -1}


def test_a_motif_over_the_origin_is_found_on_a_circle(model):
    bases = model.sequence[-6:] + model.sequence[:6]
    hits = model.find(bases)
    assert any(hit["wraps_origin"] for hit in hits)


# -- the checks after an edit ----------------------------------------------


def test_a_clean_construct_warns_about_nothing(model):
    assert model.warnings() == []


def test_one_base_inserted_into_a_gene_is_reported_as_a_frameshift(model):
    gene = model.features[index_of(model, "test gene")]
    model.insert(gene["start"] + 30, "A")
    assert any("reading frame has shifted" in message for message in model.warnings())


def test_a_new_stop_codon_part_way_through_is_reported(model):
    gene = model.features[index_of(model, "test gene")]
    model.replace(gene["start"] + 30, gene["start"] + 33, "TAA")
    messages = model.warnings()
    assert any("stop codon before its end" in message for message in messages)


def test_the_checks_name_the_feature_and_its_length(model):
    rows = model.cds_checks()
    gene = next(row for row in rows if row["label"] == "test gene")
    assert gene["length"] == 294
    assert gene["in_frame"] is True
    assert gene["internal_stops"] == 0


# -- history ---------------------------------------------------------------


def test_an_edit_can_be_undone_and_redone(model):
    before = model.sequence
    model.insert(100, "ACGTACGTAC")
    after = model.sequence
    assert model.undo() is True
    assert model.sequence == before
    assert model.redo() is True
    assert model.sequence == after


def test_undoing_puts_the_annotations_back_too(model):
    model.remove_feature(index_of(model, "lac promoter"))
    model.undo()
    assert model.features[index_of(model, "lac promoter")]["end"] == PROMOTER_AT[1]


def test_there_is_nothing_to_undo_on_a_record_just_opened(model):
    assert model.can_undo is False
    assert model.undo() is False
    assert model.can_redo is False


def test_a_new_edit_clears_what_was_undone(model):
    model.insert(100, "AAAA")
    model.undo()
    model.insert(200, "TTTT")
    assert model.can_redo is False


def test_what_was_done_is_named_in_order(model):
    model.insert(100, "ACGT")
    model.delete(0, 10)
    assert model.edits == ["Inserted 4 bp at 101", "Deleted 10 bp at 1"]


def test_the_record_read_in_is_kept_for_comparison(model):
    model.insert(100, "ACGT")
    assert model.is_modified is True
    assert model.original_sequence == plasmid().sequence
    assert "edited" in model.summary()


# -- what is handed back ---------------------------------------------------


def test_the_document_carries_the_edits_and_keeps_its_identity(model):
    record_id = model.document().record_id
    model.insert(100, "ACGTACGTAC")
    document = model.document()
    assert document.length == LENGTH + 10
    assert document.record_id == record_id
    assert document.name == "pTEST"
    assert document.topology == "circular"


def test_the_document_is_a_copy_and_not_the_model(model):
    document = model.document()
    document.features[0]["label"] = "changed elsewhere"
    assert model.features[0]["label"] == "lac promoter"


# -- the small helpers -----------------------------------------------------


def test_only_iupac_bases_survive_cleaning():
    assert clean_bases("acg t-123*NRY") == "ACGTNRY"


def test_reverse_complement_handles_ambiguity():
    assert reverse_complement("ACGTRY") == "RYACGT"


def test_an_unknown_codon_translates_to_x():
    assert translate("ACGNNN") == "TX"


def test_translation_stops_at_the_last_whole_codon():
    assert translate("ATGAA") == "M"
