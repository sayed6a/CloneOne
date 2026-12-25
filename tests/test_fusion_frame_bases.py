"""Cloning into a site that sits inside something the vector already encodes.

pET-26b(+) offers two sites around its pelB leader. NdeI holds the leader's own
start codon, so cloning there removes the leader and the gene begins its own
protein. NcoI lies downstream of it, so a gene cloned there is translated as a
fusion to the leader and has to share its reading frame - and as those ends cut,
it lands one base out of it. CloneOne used to say nothing, and the frameshift was
met in the finished construct.

What it does now is advise, not correct. The construct stays exactly what the
chosen ends give; the bases that would keep the frame are carried by the forward
primer, with a warning beside the results saying the sequence shown does not
include them.
"""

import pytest
from Bio.Seq import Seq
from conftest import PELB_DNA, PET_BACKBONE

from cloneone.legacy.cloning_workflow_tools import (
    STOP_CODON_HINT,
    digest_restriction_plan,
    frame_bases_for_fusion,
    fusion_frame_in_construct,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.primer_tools import build_cloning_primer, suggest_ladder
from cloneone.legacy.restriction_tools import cut_positions
from cloneone.legacy.sequence_utils import reverse_complement
from cloneone.services.cloning_tables import ladder_rows
from cloneone.services.frame_integrity import check_frame_integrity

LADDER = "GGTGCT"
STOPS = ("TAA", "TAG", "TGA")


def fusion(pet, left, right="XhoI", gene=None):
    """What the vector says about cloning this gene between these two sites."""

    return frame_bases_for_fusion(
        pet.sequence, gene or pet.gene, left, right, "double",
        LADDER, reverse_complement(LADDER), True, pet.features,
    )


def clone(pet, left, right="XhoI", *, frame_bases=""):
    """Build the construct, optionally with frame bases carried into it."""

    ladder = suggest_ladder(
        ENZYMES[left]["site"], [ENZYMES[right]["site"]], frame_bases, pet.gene[:20]
    )
    prepared = prepare_insert_with_restriction_sites(
        pet.gene, left, right, "double", ladder, reverse_complement(LADDER), frame_bases
    )
    digest = digest_restriction_plan(
        pet.sequence, prepared, left, right, "double", True, pet.features
    )
    assert digest.success, digest.message
    return ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)


# -- the vector this is all about -----------------------------------------


def test_the_fixture_has_the_geometry_it_stands_for(pet_like):
    """One of each site, the leader on the lower strand, NcoI in its frame."""

    cuts = {e: cut_positions(pet_like.sequence, e, True) for e in ("NdeI", "NcoI", "XhoI")}
    assert [len(where) for where in cuts.values()] == [1, 1, 1]
    # Reading against the plasmid's numbering: XhoI, then NcoI, then NdeI.
    assert cuts["XhoI"][0] < cuts["NcoI"][0] < cuts["NdeI"][0]
    leader = next(f for f in pet_like.features if "pelB" in f["label"])
    assert leader["strand"] == -1
    coding = reverse_complement(pet_like.sequence[leader["start"] : leader["end"]])
    assert str(Seq(coding).translate()) == pet_like.pelb_protein


# -- what the vector is asked -------------------------------------------


def test_a_site_that_replaces_the_leader_needs_no_frame_bases(pet_like):
    """NdeI holds pelB's start codon: a gene cloned there starts its own protein."""

    result = fusion(pet_like, "NdeI")
    assert result.fuses is False
    assert result.bases == 0
    assert result.filler == ""
    assert result.note == ""
    assert result.warning == ""


def test_a_site_inside_the_leader_asks_for_the_bases_that_keep_the_frame(pet_like):
    """NcoI fuses the gene to pelB, one base out of its frame as the ends cut."""

    result = fusion(pet_like, "NcoI")
    assert result.fuses is True
    assert result.shift == 1
    assert result.bases == 2
    assert result.filler == "GG"
    assert result.upstream == "pelB signal sequence"


def test_the_fusion_partner_is_named_so_the_user_knows_what_it_joins(pet_like):
    result = fusion(pet_like, "NcoI")
    assert "pelB signal sequence" in result.note
    assert "pelB signal sequence" in result.warning
    assert "NcoI" in result.warning


def test_the_filler_never_makes_a_stop_codon(pet_like):
    joined = "GG" + fusion(pet_like, "NcoI").filler + pet_like.gene[:3]
    assert not any(joined[i : i + 3] in STOPS for i in range(len(joined) - 2))


# -- the construct is advised on, never rewritten --------------------------


def test_the_construct_is_not_padded_behind_the_user_s_back(pet_like):
    """What is built stays the honest product of the two enzymes chosen."""

    plain = clone(pet_like, "NcoI")
    corrected = clone(pet_like, "NcoI", frame_bases=fusion(pet_like, "NcoI").filler)
    assert len(corrected.sequence) == len(plain.sequence) + 2
    # The construct CloneOne shows is the uncorrected one, and it does read out
    # of frame. That is the thing the warning is there to say.
    assert check_frame_integrity(plain.sequence, plain.features, gene_sequence=pet_like.gene).shift


def test_the_warning_says_the_shown_construct_does_not_include_the_bases(pet_like):
    """The bar is short and method-neutral; the note below it carries the remedy."""

    warning = fusion(pet_like, "NcoI").warning
    assert "does not include them" in warning
    assert "2 base(s) would correct it" in warning
    assert "The NcoI site fuses the gene to pelB signal sequence" in warning


def test_the_note_names_the_primer_as_the_place_for_the_bases(pet_like):
    """Restriction cloning fixes the frame at the primer, so the note says so."""

    note = fusion(pet_like, "NcoI").note
    assert "carried by the forward primer" in note
    assert "Clone from those primers" in note


def test_the_note_explains_that_the_primer_product_is_longer(pet_like):
    note = fusion(pet_like, "NcoI").note
    assert "Nothing is added to the construct" in note
    assert "2 base(s) longer than the one shown" in note


# -- the primer is where the bases go -------------------------------------


def test_the_forward_primer_carries_the_bases_between_the_site_and_the_gene(pet_like):
    filler = fusion(pet_like, "NcoI").filler
    annealing = pet_like.gene[:20]
    primer = build_cloning_primer(annealing, ENZYMES["NcoI"]["site"], LADDER, filler)
    assert primer == LADDER + "CCATGG" + "GG" + annealing
    assert primer.index("GG" + annealing) == primer.index("CCATGG") + len("CCATGG")


def test_the_reverse_primer_is_left_alone(pet_like):
    """Only the 5' end of the insert has a frame to keep."""

    rows = ladder_rows(
        left="NcoI", right="XhoI", left_ladder=LADDER, right_ladder=LADDER,
        forward_annealing=pet_like.gene[:20], reverse_annealing=pet_like.gene[-20:],
        frame_bases=fusion(pet_like, "NcoI").filler,
    )
    assert rows[0]["Frame bases"] == "GG"
    assert rows[1]["Frame bases"] == ""


def test_the_primer_anatomy_shows_an_empty_column_when_nothing_was_added(pet_like):
    rows = ladder_rows(
        left="NdeI", right="XhoI", left_ladder=LADDER, right_ladder=LADDER,
        forward_annealing=pet_like.gene[:20], reverse_annealing=pet_like.gene[-20:],
        frame_bases=fusion(pet_like, "NdeI").filler,
    )
    assert [row["Frame bases"] for row in rows] == ["", ""]


def test_cloning_from_the_primer_really_does_restore_the_fusion(pet_like):
    """The advice is worth giving: with those bases the protein reads through."""

    corrected = clone(pet_like, "NcoI", frame_bases=fusion(pet_like, "NcoI").filler)
    check = check_frame_integrity(
        corrected.sequence, corrected.features, gene_sequence=pet_like.gene
    )
    assert check.shift == 0
    assert check.gene_protein_found
    assert check.ok
    assert check.protein.startswith(pet_like.pelb_protein)
    assert pet_like.gene_protein in check.protein


def test_the_leader_is_absent_from_the_nde_i_protein(pet_like):
    """NdeI removes the leader, so there is nothing to stay in frame with."""

    built = clone(pet_like, "NdeI")
    check = check_frame_integrity(built.sequence, built.features, gene_sequence=pet_like.gene)
    assert check.shift == 0
    assert check.gene_protein_found
    assert pet_like.pelb_protein not in check.protein


# -- it keeps out of the way where it has nothing to say -------------------


@pytest.mark.parametrize(("left", "right"), [("NdeI", "NdeI"), ("EcoRI", "EcoRI")])
def test_a_plan_that_cannot_be_built_reports_no_fusion(pet_like, left, right):
    """Whatever is wrong with the plan, the screen's own checks report it."""

    result = fusion(pet_like, left, right)
    assert result.fuses is False
    assert result.warning == ""


def test_a_fusion_is_only_reported_when_its_partner_can_be_named(pet_like):
    """An unannotated vector gives no evidence of a fusion, so none is claimed.

    Without annotations the frame check falls back to a chance initiator, and a
    warning about a partner it cannot name tells the user nothing to act on.
    """

    bare = frame_bases_for_fusion(
        pet_like.sequence, pet_like.gene, "NcoI", "XhoI", "double",
        LADDER, reverse_complement(LADDER), True, [],
    )
    assert bare.fuses is False
    assert bare.warning == ""


# -- the same question, asked of the assembly engines ---------------------
#
# Gibson, homology and Golden Gate put the payload wherever they are pointed,
# so there the frame turns on the insertion point rather than on a pair of cut
# ends. A point one base out gives the same frameshift the wrong cloning site
# does, and it is easier to reach: the position is a number the user types.


def _leader(pet):
    return next(f for f in pet.features if "pelB" in f["label"])


def _gibson(pet, offset):
    from cloneone.legacy.cloning_tools import gibson_design

    position = _leader(pet)["start"] + offset
    result, _forward, _reverse = gibson_design(
        pet.sequence, pet.gene, position, 20, pet.features, circular=True, strand=-1
    )
    assert result.success, result.message
    return position, fusion_frame_in_construct(
        result.sequence, result.features, pet.gene,
        site=f"Inserting at base {position + 1}", remedy="position",
    ), result


def test_an_insertion_point_that_keeps_the_leader_s_frame_is_not_warned_about(pet_like):
    _position, result, construct = _gibson(pet_like, 0)
    assert result.fuses is False
    check = check_frame_integrity(
        construct.sequence, construct.features, gene_sequence=pet_like.gene
    )
    assert check.ok
    assert check.protein.startswith(pet_like.pelb_protein + "M")


@pytest.mark.parametrize(("offset", "shift", "bases"), [(1, 2, 1), (2, 1, 2)])
def test_an_insertion_point_one_or_two_bases_out_is_warned_about(pet_like, offset, shift, bases):
    position, result, _construct = _gibson(pet_like, offset)
    assert result.fuses is True
    assert (result.shift, result.bases) == (shift, bases)
    assert result.upstream == "pelB signal sequence"
    assert f"base {position + 1}" in result.warning


def test_the_overlap_engines_are_told_to_move_the_point_not_to_use_a_primer(pet_like):
    """The remedy names what this method actually lets the user change."""

    _position, result, _construct = _gibson(pet_like, 2)
    assert "Moving the insertion point by 2 base(s)" in result.note
    assert "recognition site" not in result.note


def test_golden_gate_is_told_about_its_overhang(pet_like):
    from cloneone.legacy.cloning_tools import golden_gate_design

    position = _leader(pet_like)["start"] + 2
    built = golden_gate_design(
        pet_like.sequence, pet_like.gene, position, "AATG", "GCTT",
        pet_like.features, enzyme="BsmBI", strand=-1,
    )
    assert built.success, built.message
    result = fusion_frame_in_construct(
        built.sequence, built.features, pet_like.gene,
        site=f"Inserting at base {position + 1}", remedy="overhang",
    )
    assert result.fuses is True
    assert "5' fusion overhang" in result.note


def test_reading_a_construct_that_holds_no_gene_claims_nothing(pet_like):
    """Whatever else is wrong, this function reports no fusion rather than guessing."""

    result = fusion_frame_in_construct(pet_like.sequence, pet_like.features, "ATGAAATAG")
    assert result.fuses is False
    assert result.warning == ""


# -- the two things that are not an upstream fusion -----------------------
#
# A stop codon between the start codon and the payload ends translation
# whatever frame the payload is in; and a C-terminal tag is reached only when
# the payload's own stop codon is out of the way and its length keeps the tag
# in frame. Neither is put right by moving the payload into frame, so each
# says its own remedy.

def test_a_payload_that_keeps_its_stop_codon_blocks_the_vector_s_tag(pet_like):
    """The fimA case: the clone is perfect and the tag is still never made."""

    result = fusion(pet_like, "NdeI")
    assert result.fuses is False, "NdeI needs no frame bases, so only the tag is at issue"
    tags = [extra for extra in result.extras if extra.kind == "c-terminal-tag"]
    assert len(tags) == 1
    assert "6xHis is not translated" in tags[0].warning
    assert "own stop codon" in tags[0].warning


def test_the_tag_warning_is_recognised_from_the_name_a_vector_really_uses(pet_like):
    """pET-26b(+) calls it "6xHis", which is not the word "tag"."""

    from cloneone.services.frame_integrity import _is_element

    tag = next(f for f in pet_like.features if f["label"] == "6xHis")
    assert _is_element(tag) is True


def test_a_payload_without_a_stop_codon_reads_into_the_tag(pet_like):
    """Nothing to warn about: this is what the option to remove the stop is for."""

    import dataclasses

    without = dataclasses.replace(pet_like, gene=pet_like.gene[:-3])
    result = fusion(without, "NdeI")
    assert [extra for extra in result.extras if extra.kind == "c-terminal-tag"] == []


def test_the_tag_note_names_the_control_only_where_there_is_one(pet_like):
    """The RNA screen has no remove-stop option, so it must not promise one."""

    with_hint = frame_bases_for_fusion(
        pet_like.sequence, pet_like.gene, "NdeI", "XhoI", "double",
        LADDER, reverse_complement(LADDER), True, pet_like.features,
        hint=STOP_CODON_HINT,
    )
    without_hint = fusion(pet_like, "NdeI")
    assert "option to remove the terminal stop codon" in with_hint.extras[0].note
    assert "option to remove" not in without_hint.extras[0].note


def test_a_site_whose_own_sequence_carries_a_stop_is_reported_as_such(pet_like):
    """The CTAG family - XbaI, SpeI, NheI, AvrII - all carry a stop in frame 2."""

    reading = (
        "TTAATACGACTCACTATAGGGGAATTGTGAGCGGATAACAATTCCCCTCTAGAAATAATTTTGTTT"
        "AACTTTAAGAAGGAGATATACAT"
        + PELB_DNA
        + "G"
        + "GCTAGC"
        + "GGTACC"
        + "CTCGAG"
        + "TGACAAAGCC"
    )
    vector = reverse_complement(reading) + PET_BACKBONE
    total = len(reading)

    def minus(sub):
        at = reading.index(sub)
        return total - (at + len(sub)), total - at

    features = [
        {"type": "RBS", "label": "RBS", "strand": -1,
         "start": minus("AAGGAGATATA")[0], "end": minus("AAGGAGATATA")[1]},
        {"type": "sig_peptide", "label": "pelB signal sequence", "strand": -1,
         "start": minus(PELB_DNA)[0], "end": minus(PELB_DNA)[1]},
    ]
    result = frame_bases_for_fusion(
        vector, pet_like.gene, "NheI", "XhoI", "double", LADDER, reverse_complement(LADDER),
        True, features,
    )
    stops = [extra for extra in result.extras if extra.kind == "stop-before-payload"]
    assert len(stops) == 1
    assert "Translation ends before the gene" in stops[0].warning
    assert "not translated at all" in stops[0].warning
    # Adding bases cannot help, and the note says so rather than implying it can.
    assert "adding bases cannot" in stops[0].note.lower()
    assert "XbaI, SpeI, NheI, AvrII" in stops[0].note


def test_a_downstream_tag_is_never_mistaken_for_an_upstream_partner(pet_like):
    """A regression: the motif scan's side was dropped when it was recorded.

    The vector's own C-terminal His6 was being named as the thing the payload
    fuses to, which is upstream of it and not where it is.
    """

    position, result, _construct = _gibson(pet_like, 1)
    assert result.fuses is True
    assert result.upstream == "pelB signal sequence"
    assert "His6" not in result.warning
    assert f"base {position + 1}" in result.warning
