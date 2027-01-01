"""Does the variant consequence classifier say the right thing about biology?

``mutation_tools.py`` decides whether a variant is synonymous, missense,
nonsense, start-loss, stop-loss, an in-frame indel or a frameshift; it builds
HGVS-style protein notation; and it assigns the ``LOW``/``REVIEW``/``HIGH``
review priority a user reads as guidance about which variants deserve
attention. It is reached from three call sites in ``cloneone/ui/workbench.py``
(``:2384``, ``:2425``, ``:2643``) by way of ``consequences_from_comparison``.

Until this file existed the whole chain was executed **zero times** by the test
suite -- the finding recorded as H-11 in ``docs/audit/MASTER_AUDIT_REGISTER.md``,
discovered by the coverage measurement in ``docs/audit/COVERAGE_REPORT.md``.
Wrong output here is wrong biological interpretation presented with
confidence, which is why it is tested as science rather than as plumbing.

**The expected values below are worked out by hand from the standard genetic
code and written in as literals.** Nothing here asserts that the classifier
agrees with itself, and nothing re-derives an expectation by calling the code
under test or by translating with Biopython at assertion time -- that would be
the circular validation the project's audit plan warns against. The fixtures
are small enough to check by eye, and each one's codon table is spelled out in
the comment above it so a reader can confirm the arithmetic without running
anything.

Whether Biopython's table 1 is itself correct is a separate question, anchored
against NCBI's deposited ``/translation`` qualifiers in
``tests/science/test_translation_ground_truth.py``.
"""

from __future__ import annotations

import pytest

from cloneone.legacy.alignment_tools import Variant
from cloneone.legacy.mutation_tools import (
    classify_indel,
    classify_snv,
    consequences_from_comparison,
    group_adjacent_variants,
)

# --------------------------------------------------------------------------
# Plus-strand fixture.
#
#   CCCC ATGAAAGGGTGTTAA GGGG      cds_start0 = 4, cds_end0 = 19
#   0123 4              18 19..22
#
# CDS reads ATG AAA GGG TGT TAA = Met Lys Gly Cys Ter, so:
#
#   codon 1  ATG  M  genomic 4,5,6
#   codon 2  AAA  K  genomic 7,8,9
#   codon 3  GGG  G  genomic 10,11,12
#   codon 4  TGT  C  genomic 13,14,15
#   codon 5  TAA  *  genomic 16,17,18
# --------------------------------------------------------------------------
REF = "CCCC" + "ATGAAAGGGTGTTAA" + "GGGG"
CDS_START0 = 4
CDS_END0 = 19


def _substitute(sequence: str, index0: int, base: str) -> str:
    """The sequence with one base replaced, so a fixture stays readable."""
    return sequence[:index0] + base + sequence[index0 + 1 :]


class TestClassifySnvOnThePlusStrand:
    """One base changed, read in the forward direction."""

    def test_a_silent_third_position_change_is_synonymous(self):
        # Codon 2 AAA -> AAG. Both are Lys, so the protein is unchanged.
        observed = _substitute(REF, 9, "G")
        result = classify_snv(REF, observed, 9, CDS_START0, CDS_END0)

        assert result.consequence == "synonymous"
        assert result.ref_codon == "AAA"
        assert result.alt_codon == "AAG"
        assert result.ref_aa == "K"
        assert result.alt_aa == "K"
        assert result.codon_number == 2
        assert result.protein_notation == "p.Lys2="
        assert result.review_priority == "LOW"
        assert result.dna_class == "substitution"
        assert result.dna_position_1based == 10
        assert result.cds_position_1based == 6
        assert result.reference == "A"
        assert result.observed == "G"

    def test_a_change_of_amino_acid_is_missense(self):
        # Codon 4 TGT -> TAT, Cys -> Tyr.
        observed = _substitute(REF, 14, "A")
        result = classify_snv(REF, observed, 14, CDS_START0, CDS_END0)

        assert result.consequence == "missense"
        assert result.ref_codon == "TGT"
        assert result.alt_codon == "TAT"
        assert result.ref_aa == "C"
        assert result.alt_aa == "Y"
        assert result.codon_number == 4
        assert result.protein_notation == "p.Cys4Tyr"
        assert result.review_priority == "REVIEW"
        assert result.cds_position_1based == 11

    def test_a_new_stop_codon_is_nonsense(self):
        # Codon 4 TGT -> TGA, Cys -> Ter.
        observed = _substitute(REF, 15, "A")
        result = classify_snv(REF, observed, 15, CDS_START0, CDS_END0)

        assert result.consequence == "nonsense"
        assert result.ref_codon == "TGT"
        assert result.alt_codon == "TGA"
        assert result.ref_aa == "C"
        assert result.alt_aa == "*"
        assert result.codon_number == 4
        assert result.protein_notation == "p.Cys4Ter"
        assert result.review_priority == "HIGH"

    def test_losing_the_initiator_methionine_is_start_loss(self):
        # Codon 1 ATG -> ACG, Met -> Thr. Reported as p.Met1? because where
        # translation now begins, if anywhere, is not something the classifier
        # claims to know.
        observed = _substitute(REF, 5, "C")
        result = classify_snv(REF, observed, 5, CDS_START0, CDS_END0)

        assert result.consequence == "start-loss"
        assert result.ref_codon == "ATG"
        assert result.alt_codon == "ACG"
        assert result.ref_aa == "M"
        assert result.alt_aa == "T"
        assert result.codon_number == 1
        assert result.protein_notation == "p.Met1?"
        assert result.review_priority == "HIGH"

    def test_losing_the_stop_codon_is_stop_loss(self):
        # Codon 5 TAA -> CAA, Ter -> Gln. Translation would read through, so
        # the notation carries the ext? suffix.
        observed = _substitute(REF, 16, "C")
        result = classify_snv(REF, observed, 16, CDS_START0, CDS_END0)

        assert result.consequence == "stop-loss"
        assert result.ref_codon == "TAA"
        assert result.alt_codon == "CAA"
        assert result.ref_aa == "*"
        assert result.alt_aa == "Q"
        assert result.codon_number == 5
        assert result.protein_notation == "p.Ter5Glnext?"
        assert result.review_priority == "REVIEW"

    def test_a_synonymous_change_at_the_start_codon_is_not_start_loss(self):
        # The start-loss branch is guarded on the amino acid changing, not on
        # the position alone. ATG -> ATG cannot be produced, so this uses
        # codon 1 position 3 held at its own base: a no-op substitution still
        # classifies as synonymous rather than start-loss.
        result = classify_snv(REF, REF, 6, CDS_START0, CDS_END0)

        assert result.consequence == "synonymous"
        assert result.codon_number == 1
        assert result.protein_notation == "p.Met1="
        assert result.review_priority == "LOW"

    def test_an_internal_methionine_changing_is_missense_not_start_loss(self):
        # The start-loss branch must be guarded on codon 1, not merely on the
        # reference residue being Met. This fixture reads
        # ATG AAA ATG TGT TAA = Met Lys Met Cys Ter, and codon 3's ATG -> ACG
        # takes Met to Thr somewhere in the middle of the protein, which is an
        # ordinary missense change -- translation still starts where it did.
        reference = "CCCC" + "ATGAAAATGTGTTAA" + "GGGG"
        observed = _substitute(reference, 11, "C")
        result = classify_snv(reference, observed, 11, CDS_START0, CDS_END0)

        assert result.consequence == "missense"
        assert result.ref_codon == "ATG"
        assert result.alt_codon == "ACG"
        assert result.ref_aa == "M"
        assert result.alt_aa == "T"
        assert result.codon_number == 3
        assert result.protein_notation == "p.Met3Thr"
        assert result.review_priority == "REVIEW"

    @pytest.mark.parametrize("position", [0, 3, 19, 22])
    def test_a_variant_outside_the_cds_is_reported_as_non_coding(self, position):
        observed = _substitute(REF, position, "T" if REF[position] != "T" else "A")
        result = classify_snv(REF, observed, position, CDS_START0, CDS_END0)

        assert result.consequence == "non-coding"
        assert result.review_priority == "LOW"
        assert result.note == "Variant lies outside the selected CDS."
        # No codon can be named for a position that is not in the CDS.
        assert result.cds_position_1based is None
        assert result.codon_number is None
        assert result.ref_codon is None
        assert result.alt_codon is None
        assert result.protein_notation is None

    def test_the_cds_boundaries_are_half_open(self):
        # cds_end0 is exclusive: 18 is the last coding base, 19 is not coding.
        assert classify_snv(REF, REF, 18, CDS_START0, CDS_END0).consequence != "non-coding"
        assert classify_snv(REF, REF, 19, CDS_START0, CDS_END0).consequence == "non-coding"
        # cds_start0 is inclusive.
        assert classify_snv(REF, REF, 4, CDS_START0, CDS_END0).consequence != "non-coding"
        assert classify_snv(REF, REF, 3, CDS_START0, CDS_END0).consequence == "non-coding"

    def test_the_reported_context_is_the_window_either_side_of_the_variant(self):
        # Radius 9, clipped at the sequence ends.
        observed = _substitute(REF, 14, "A")
        result = classify_snv(REF, observed, 14, CDS_START0, CDS_END0)

        assert result.ref_context == REF[5:23]
        assert result.alt_context == observed[5:23]
        assert len(result.ref_context) == 18


# --------------------------------------------------------------------------
# Minus-strand fixture.
#
#   CCCC TTAACACCCTTTCAT GGGG      cds_start0 = 4, cds_end0 = 19
#
# The genomic slice reverse-complements to the same ATGAAAGGGTGTTAA as above,
# so the CDS again reads Met Lys Gly Cys Ter. CDS offset 10 -- the G of codon
# 4's TGT -- is the complement of genomic index 8, because for strand -1 the
# offset is cds_end0 - 1 - genomic_pos0 = 18 - 8.
# --------------------------------------------------------------------------
REF_MINUS = "CCCC" + "TTAACACCCTTTCAT" + "GGGG"


class TestClassifySnvOnTheMinusStrand:
    """The reverse-complementing path, where an off-by-one would hide."""

    def test_a_missense_change_is_found_at_the_right_codon(self):
        # Genomic 8 C -> T makes CDS offset 10 read A, so codon 4 TGT -> TAT,
        # Cys -> Tyr: the same amino-acid change as the plus-strand case, but
        # reached through the reverse complement.
        observed = _substitute(REF_MINUS, 8, "T")
        result = classify_snv(REF_MINUS, observed, 8, CDS_START0, CDS_END0, strand=-1)

        assert result.consequence == "missense"
        assert result.ref_codon == "TGT"
        assert result.alt_codon == "TAT"
        assert result.ref_aa == "C"
        assert result.alt_aa == "Y"
        assert result.codon_number == 4
        assert result.protein_notation == "p.Cys4Tyr"
        assert result.cds_position_1based == 11

    def test_the_reported_alleles_stay_on_the_forward_strand(self):
        # Deliberate and worth pinning: ref_codon/alt_codon are given in the
        # reading direction, but the reference and observed alleles are the
        # bases as they appear in the submitted sequence, uncomplemented.
        # A reader comparing 'C'/'T' against codon TGT/TAT needs to know this.
        observed = _substitute(REF_MINUS, 8, "T")
        result = classify_snv(REF_MINUS, observed, 8, CDS_START0, CDS_END0, strand=-1)

        assert result.reference == "C"
        assert result.observed == "T"
        assert result.dna_position_1based == 9

    def test_the_first_codon_of_a_minus_strand_cds_is_at_the_high_coordinate(self):
        # Codon 1 occupies CDS offsets 0,1,2 = genomic 18,17,16. Changing
        # genomic 18 therefore hits the initiator, not the stop.
        observed = _substitute(REF_MINUS, 18, "G")
        result = classify_snv(REF_MINUS, observed, 18, CDS_START0, CDS_END0, strand=-1)

        assert result.codon_number == 1
        assert result.ref_codon == "ATG"
        assert result.consequence == "start-loss"
        assert result.protein_notation == "p.Met1?"

    def test_the_stop_codon_of_a_minus_strand_cds_is_at_the_low_coordinate(self):
        # Codon 5 occupies CDS offsets 12,13,14 = genomic 6,5,4.
        result = classify_snv(REF_MINUS, REF_MINUS, 4, CDS_START0, CDS_END0, strand=-1)

        assert result.codon_number == 5
        assert result.ref_codon == "TAA"
        assert result.ref_aa == "*"


# --------------------------------------------------------------------------
# Frameshift fixture.
#
#   CCCC ATGCCCTTAACCTAA GGGG   -> CDS ATG CCC TTA ACC TAA = Met Pro Leu Thr Ter
#
# Deleting genomic index 7 (the first C of codon 2) shifts everything after it.
# From codon 2 onward the reference tail reads CCC TTA ACC TAA = Pro Leu Thr
# Ter, and the shifted tail reads CCT TAA CCT AAG = Pro Ter Pro Lys -- so a
# premature stop appears one residue downstream of the shift.
# --------------------------------------------------------------------------
REF_FS = "CCCC" + "ATGCCCTTAACCTAA" + "GGGG"


class TestClassifyIndel:
    """Insertions and deletions, and whether the frame survives them."""

    def test_a_single_base_deletion_is_a_frameshift_and_finds_the_new_stop(self):
        observed = REF_FS[:7] + REF_FS[8:]
        result = classify_indel(REF_FS, observed, 7, "C", "-", CDS_START0, CDS_END0)

        assert result.consequence == "frameshift"
        assert result.dna_class == "deletion"
        assert result.frame_preserved is False
        assert result.review_priority == "HIGH"
        assert result.codon_number == 2
        assert result.protein_notation == "p.2fs"
        assert result.cds_position_1based == 4
        assert result.dna_position_1based == 8
        # Hand-worked above: reference tail Pro Leu Thr Ter, shifted tail
        # Pro Ter Pro Lys, so the first stop is 1 residue in.
        assert result.aa_ref_context == "PLT*"
        assert result.aa_alt_context == "P*PK"
        assert result.premature_stop_distance_aa == 1
        assert "not a multiple of 3" in result.note

    def test_a_three_base_deletion_preserves_the_reading_frame(self):
        # Codon 2's AAA removed entirely: the protein loses one residue and
        # everything downstream keeps its frame.
        observed = REF[:7] + REF[10:]
        result = classify_indel(REF, observed, 7, "AAA", "-", CDS_START0, CDS_END0)

        assert result.consequence == "in-frame deletion"
        assert result.dna_class == "deletion"
        assert result.frame_preserved is True
        assert result.review_priority == "REVIEW"
        assert result.codon_number == 2
        assert result.protein_notation == "p.2del"
        assert result.premature_stop_distance_aa is None
        assert "multiple of 3" in result.note

    def test_a_three_base_insertion_preserves_the_reading_frame(self):
        observed = REF[:7] + "TTT" + REF[7:]
        result = classify_indel(REF, observed, 7, "-", "TTT", CDS_START0, CDS_END0)

        assert result.consequence == "in-frame insertion"
        assert result.dna_class == "insertion"
        assert result.frame_preserved is True
        assert result.review_priority == "REVIEW"
        assert result.protein_notation == "p.2ins"

    @pytest.mark.parametrize("inserted", ["T", "TT", "TTTT"])
    def test_an_insertion_that_is_not_a_multiple_of_three_is_a_frameshift(self, inserted):
        observed = REF[:7] + inserted + REF[7:]
        result = classify_indel(REF, observed, 7, "-", inserted, CDS_START0, CDS_END0)

        assert result.consequence == "frameshift"
        assert result.dna_class == "insertion"
        assert result.frame_preserved is False
        assert result.review_priority == "HIGH"

    @pytest.mark.parametrize("deleted", ["C", "CC", "CCCT"])
    def test_a_deletion_that_is_not_a_multiple_of_three_is_a_frameshift(self, deleted):
        observed = REF_FS[:7] + REF_FS[7 + len(deleted) :]
        result = classify_indel(REF_FS, observed, 7, deleted, "-", CDS_START0, CDS_END0)

        assert result.consequence == "frameshift"
        assert result.frame_preserved is False
        assert result.review_priority == "HIGH"

    def test_a_six_base_deletion_preserves_the_frame(self):
        observed = REF[:7] + REF[13:]
        result = classify_indel(REF, observed, 7, "AAAGGG", "-", CDS_START0, CDS_END0)

        assert result.consequence == "in-frame deletion"
        assert result.frame_preserved is True

    def test_an_indel_outside_the_cds_is_reported_as_non_coding(self):
        observed = REF[:1] + REF[2:]
        result = classify_indel(REF, observed, 1, "C", "-", CDS_START0, CDS_END0)

        assert result.consequence == "non-coding"
        assert result.review_priority == "LOW"
        assert result.cds_position_1based is None
        assert result.codon_number is None
        assert result.frame_preserved is None
        assert result.note == "Variant lies outside the selected CDS."

    def test_a_minus_strand_indel_numbers_its_codon_from_the_high_coordinate(self):
        # Genomic 16 is CDS offset 18 - 16 = 2, which is still codon 1.
        result = classify_indel(
            REF_MINUS,
            REF_MINUS[:16] + REF_MINUS[17:],
            16,
            "C",
            "-",
            CDS_START0,
            CDS_END0,
            strand=-1,
        )

        assert result.codon_number == 1
        assert result.cds_position_1based == 3
        assert result.consequence == "frameshift"

    def test_a_dash_allele_and_an_empty_allele_mean_the_same_thing(self):
        observed = REF[:7] + REF[10:]
        with_dash = classify_indel(REF, observed, 7, "AAA", "-", CDS_START0, CDS_END0)
        with_empty = classify_indel(REF, observed, 7, "AAA", "", CDS_START0, CDS_END0)

        assert with_dash.consequence == with_empty.consequence == "in-frame deletion"
        assert with_dash.frame_preserved == with_empty.frame_preserved

    @pytest.mark.xfail(
        strict=True,
        reason=(
            "Latent defect: classify_indel derives everything from the net "
            "length change, so an equal-length allele pair (delta 0) is "
            "labelled an in-frame deletion even though nothing is deleted. "
            "Not reachable through consequences_from_comparison, which only "
            "ever sends it strictly-longer or strictly-shorter alleles, so it "
            "is a direct-call API defect rather than a live one. Recorded "
            "under H-11 in docs/audit/MASTER_AUDIT_REGISTER.md."
        ),
    )
    def test_an_equal_length_allele_pair_is_not_a_deletion(self):
        observed = REF[:7] + "GT" + REF[9:]
        result = classify_indel(REF, observed, 7, "AA", "GT", CDS_START0, CDS_END0)

        assert result.dna_class != "deletion"
        assert result.consequence != "in-frame deletion"


class TestDegenerateCodons:
    """Ambiguity codes, which a Sanger consensus routinely carries.

    These pin the consolidation recorded under H-11: ``_translate_codon`` used
    to return "X" for any codon containing a base outside ACGT, which both
    contradicted the ``aa_ref_context`` field of the same record and collapsed
    distinguishable codons together. It now delegates to the shared memoised
    translator, so a degenerate codon that specifies one amino acid in every
    reading is named, and one that genuinely does not is still "X".
    """

    def test_a_codon_that_is_unambiguous_despite_an_n_is_resolved(self):
        # GCA, GCC, GCG and GCT are all Ala, so GCN is Ala whatever the N is.
        reference = "CCCC" + "ATGGCNGGGTGTTAA" + "GGGG"
        observed = _substitute(reference, 7, "A")
        result = classify_snv(reference, observed, 7, CDS_START0, CDS_END0)

        assert result.ref_aa == "A"
        assert result.ref_codon == "GCN"

    def test_two_different_degenerate_codons_are_not_called_synonymous(self):
        # The defect this closes. GCN is Ala in all four readings and GGN is
        # Gly in all four, so this is a real Ala -> Gly substitution. While
        # both collapsed to "X" it was reported as synonymous at LOW priority
        # -- a verification tool silently passing a changed residue.
        reference = "CCCC" + "ATGGCNGGGTGTTAA" + "GGGG"
        observed = _substitute(reference, 8, "G")
        result = classify_snv(reference, observed, 8, CDS_START0, CDS_END0)

        assert result.ref_codon == "GCN"
        assert result.alt_codon == "GGN"
        assert result.ref_aa == "A"
        assert result.alt_aa == "G"
        assert result.consequence == "missense"
        assert result.protein_notation == "p.Ala2Gly"
        assert result.review_priority == "REVIEW"

    def test_the_named_residue_agrees_with_the_context_beside_it(self):
        # One record must not say "X" in ref_aa while spelling the residue out
        # in aa_ref_context, which is what it did before the consolidation.
        reference = "CCCC" + "ATGGCNGGGTGTTAA" + "GGGG"
        observed = _substitute(reference, 8, "G")
        result = classify_snv(reference, observed, 8, CDS_START0, CDS_END0)

        assert result.aa_ref_context.startswith("MA")
        assert result.aa_alt_context.startswith("MG")
        assert result.aa_ref_context[1] == result.ref_aa
        assert result.aa_alt_context[1] == result.alt_aa

    def test_a_genuinely_ambiguous_codon_is_still_unknown(self):
        # AAA and AAG are Lys but AAC and AAT are Asn, so AAN names no single
        # residue and "X" is the honest answer rather than a guess.
        reference = "CCCC" + "ATGAANGGGTGTTAA" + "GGGG"
        result = classify_snv(reference, reference, 7, CDS_START0, CDS_END0)

        assert result.ref_codon == "AAN"
        assert result.ref_aa == "X"

    def test_an_unknown_residue_is_written_as_xaa_in_the_notation(self):
        # AAN (unknown) -> ACN (Thr in all four readings).
        reference = "CCCC" + "ATGAANGGGTGTTAA" + "GGGG"
        observed = _substitute(reference, 8, "C")
        result = classify_snv(reference, observed, 8, CDS_START0, CDS_END0)

        assert result.ref_aa == "X"
        assert result.alt_aa == "T"
        assert result.consequence == "missense"
        assert result.protein_notation == "p.Xaa2Thr"


class TestGroupAdjacentVariants:
    """Which aligner rows describe one event and which describe several."""

    def test_no_variants_gives_no_groups(self):
        assert group_adjacent_variants([]) == []

    def test_substitutions_are_never_merged(self):
        variants = [
            Variant("substitution", 10, "A", "G"),
            Variant("substitution", 11, "C", "T"),
            Variant("substitution", 12, "G", "A"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "substitution", "pos": 10, "ref": "A", "alt": "G"},
            {"type": "substitution", "pos": 11, "ref": "C", "alt": "T"},
            {"type": "substitution", "pos": 12, "ref": "G", "alt": "A"},
        ]

    def test_consecutive_deletions_become_one_event(self):
        variants = [
            Variant("deletion", 10, "A", "-"),
            Variant("deletion", 11, "C", "-"),
            Variant("deletion", 12, "G", "-"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "deletion", "pos": 10, "ref": "ACG", "alt": "-"}
        ]

    def test_a_gap_between_deletions_keeps_them_separate(self):
        variants = [
            Variant("deletion", 10, "A", "-"),
            Variant("deletion", 12, "G", "-"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "deletion", "pos": 10, "ref": "A", "alt": "-"},
            {"type": "deletion", "pos": 12, "ref": "G", "alt": "-"},
        ]

    def test_insertions_at_one_anchor_become_one_event(self):
        # The aligner reports an inserted run as several rows sharing the
        # reference position they follow.
        variants = [
            Variant("insertion", 10, "-", "A"),
            Variant("insertion", 10, "-", "C"),
            Variant("insertion", 10, "-", "G"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "insertion", "pos": 10, "ref": "-", "alt": "ACG"}
        ]

    def test_insertions_at_different_anchors_stay_separate(self):
        variants = [
            Variant("insertion", 10, "-", "A"),
            Variant("insertion", 14, "-", "C"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "insertion", "pos": 10, "ref": "-", "alt": "A"},
            {"type": "insertion", "pos": 14, "ref": "-", "alt": "C"},
        ]

    def test_a_change_of_type_ends_a_run(self):
        variants = [
            Variant("deletion", 10, "A", "-"),
            Variant("deletion", 11, "C", "-"),
            Variant("substitution", 12, "G", "A"),
            Variant("deletion", 13, "T", "-"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "deletion", "pos": 10, "ref": "AC", "alt": "-"},
            {"type": "substitution", "pos": 12, "ref": "G", "alt": "A"},
            {"type": "deletion", "pos": 13, "ref": "T", "alt": "-"},
        ]

    def test_an_unrecognised_type_is_dropped_rather_than_guessed_at(self):
        variants = [
            Variant("substitution", 10, "A", "G"),
            Variant("inversion", 11, "C", "G"),
            Variant("substitution", 12, "G", "A"),
        ]
        assert group_adjacent_variants(variants) == [
            {"type": "substitution", "pos": 10, "ref": "A", "alt": "G"},
            {"type": "substitution", "pos": 12, "ref": "G", "alt": "A"},
        ]

    def test_a_single_deletion_is_still_grouped(self):
        assert group_adjacent_variants([Variant("deletion", 10, "A", "-")]) == [
            {"type": "deletion", "pos": 10, "ref": "A", "alt": "-"}
        ]


class TestConsequencesFromComparison:
    """The entry point the workbench actually calls."""

    def test_no_variants_gives_no_consequences(self):
        assert consequences_from_comparison(REF, REF, [], CDS_START0, CDS_END0) == []

    def test_a_substitution_is_routed_to_the_snv_classifier(self):
        # Reference position 15 is 1-based, so genomic index 14: codon 4's
        # middle base, TGT -> TAT.
        observed = _substitute(REF, 14, "A")
        results = consequences_from_comparison(
            REF, observed, [Variant("substitution", 15, "G", "A")], CDS_START0, CDS_END0
        )

        assert len(results) == 1
        assert results[0].consequence == "missense"
        assert results[0].protein_notation == "p.Cys4Tyr"

    def test_adjacent_deletions_are_reported_as_one_consequence(self):
        # Three aligner rows, one biological event, and because the run is
        # three bases long the frame survives it. Reporting three separate
        # frameshifts here would be wrong three times over.
        observed = REF[:7] + REF[10:]
        variants = [
            Variant("deletion", 8, "A", "-"),
            Variant("deletion", 9, "A", "-"),
            Variant("deletion", 10, "A", "-"),
        ]
        results = consequences_from_comparison(REF, observed, variants, CDS_START0, CDS_END0)

        assert len(results) == 1
        assert results[0].consequence == "in-frame deletion"
        assert results[0].frame_preserved is True

    def test_an_insertion_run_is_reported_as_one_consequence(self):
        observed = REF[:7] + "TT" + REF[7:]
        variants = [
            Variant("insertion", 8, "-", "T"),
            Variant("insertion", 8, "-", "T"),
        ]
        results = consequences_from_comparison(REF, observed, variants, CDS_START0, CDS_END0)

        assert len(results) == 1
        assert results[0].consequence == "frameshift"
        assert results[0].dna_class == "insertion"

    def test_a_substitution_past_the_end_of_either_sequence_is_dropped(self):
        # The observed sequence can be shorter than the reference, and a
        # position that does not exist in both cannot be read at all.
        short_observation = REF[:12]
        results = consequences_from_comparison(
            REF,
            short_observation,
            [Variant("substitution", 20, "G", "A")],
            CDS_START0,
            CDS_END0,
        )

        assert results == []

    def test_mixed_variants_keep_their_order(self):
        observed = _substitute(REF, 5, "C")
        observed = _substitute(observed, 14, "A")
        variants = [
            Variant("substitution", 6, "T", "C"),
            Variant("substitution", 15, "G", "A"),
        ]
        results = consequences_from_comparison(REF, observed, variants, CDS_START0, CDS_END0)

        assert [r.consequence for r in results] == ["start-loss", "missense"]
        assert [r.codon_number for r in results] == [1, 4]

    def test_the_minus_strand_is_carried_through_to_the_classifier(self):
        observed = _substitute(REF_MINUS, 8, "T")
        results = consequences_from_comparison(
            REF_MINUS,
            observed,
            [Variant("substitution", 9, "C", "T")],
            CDS_START0,
            CDS_END0,
            strand=-1,
        )

        assert len(results) == 1
        assert results[0].protein_notation == "p.Cys4Tyr"
