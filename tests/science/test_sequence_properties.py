"""Generative properties of the shared sequence primitives.

Every tool in CloneOne stands on a handful of operations -- complement,
reverse, reverse-complement, translate -- applied to a 15-symbol alphabet that
includes ten ambiguity codes. Example-based tests pick inputs a person thought
of. The inputs that have actually caused trouble here were not thought of:
``VALIDATION_STATUS.md`` records ``reverse_complement`` being fixed "after a
real defect in which cleaning deleted them", meaning the ambiguity codes, and
H-11 found a classifier that collapsed every degenerate codon onto one value
and so called a real substitution synonymous. Both are failures in the same
region of the input space. This file is the finding recorded as H-02.

What a property test buys here is coverage of the *alphabet* rather than of
the lines. Hypothesis draws sequences over all fifteen symbols with mixed case
and embedded whitespace, so the ambiguity codes are present in the ordinary
case rather than in a special test somebody remembered to write.

The properties are stated as mathematics about the operations, not as expected
outputs: an involution is an involution for every input or it is not one. That
makes them a different kind of evidence from
``tests/science/test_translation_ground_truth.py``, which anchors what the
residues *are* against NCBI's deposited qualifiers. A primitive can satisfy
every property here and still translate against the wrong table; the two files
fail on different mistakes, which is the division of labour intended.
"""

from __future__ import annotations

from hypothesis import assume, given, settings
from hypothesis import strategies as st

from cloneone.services.sequence_operations import (
    complement_iupac,
    normalize_iupac_dna,
    reverse_complement_iupac,
    reverse_iupac,
)

#: The alphabet the services accept. Four modules agree on exactly these
#: fifteen symbols; see TestTheAlphabetIsAgreedAcross.
IUPAC_SYMBOLS = "ACGTRYSWKMBDHVN"
UNAMBIGUOUS = "ACGT"
AMBIGUITY_CODES = "RYSWKMBDHVN"

dna = st.text(alphabet=IUPAC_SYMBOLS, min_size=1, max_size=120)
unambiguous_dna = st.text(alphabet=UNAMBIGUOUS, min_size=1, max_size=120)
#: Sequence as it arrives from a paper, a spreadsheet or a FASTA record.
messy_dna = st.text(alphabet=IUPAC_SYMBOLS + "acgtryswkmbdhvn \t\n", min_size=1, max_size=120)


class TestReverseComplementIsAnInvolution:
    """Reading the other strand twice returns the original strand."""

    @given(dna)
    def test_applying_it_twice_returns_the_input(self, sequence):
        assert reverse_complement_iupac(reverse_complement_iupac(sequence)) == sequence

    @given(dna)
    def test_complement_applied_twice_returns_the_input(self, sequence):
        assert complement_iupac(complement_iupac(sequence)) == sequence

    @given(dna)
    def test_reverse_applied_twice_returns_the_input(self, sequence):
        assert reverse_iupac(reverse_iupac(sequence)) == sequence

    @given(messy_dna)
    def test_it_survives_case_and_whitespace(self, sequence):
        assume(normalize_iupac_dna_or_none(sequence) is not None)
        normalized = normalize_iupac_dna(sequence)
        assert reverse_complement_iupac(reverse_complement_iupac(sequence)) == normalized


def normalize_iupac_dna_or_none(sequence):
    try:
        return normalize_iupac_dna(sequence)
    except ValueError:
        return None


class TestTheThreeOperationsAgreeWithEachOther:
    """Reverse-complement is reverse composed with complement, either way round."""

    @given(dna)
    def test_reverse_complement_is_reverse_of_complement(self, sequence):
        assert reverse_complement_iupac(sequence) == complement_iupac(sequence)[::-1]

    @given(dna)
    def test_reverse_complement_is_complement_of_reverse(self, sequence):
        assert reverse_complement_iupac(sequence) == complement_iupac(reverse_iupac(sequence))

    @given(dna)
    def test_complement_and_reverse_commute(self, sequence):
        # The two orders are the same operation, which is why the
        # implementation is free to pick either.
        assert complement_iupac(reverse_iupac(sequence)) == reverse_iupac(
            complement_iupac(sequence)
        )


class TestNothingIsLostOrInvented:
    @given(dna)
    def test_length_is_preserved(self, sequence):
        assert len(reverse_complement_iupac(sequence)) == len(sequence)
        assert len(complement_iupac(sequence)) == len(sequence)
        assert len(reverse_iupac(sequence)) == len(sequence)

    @given(dna)
    def test_the_alphabet_is_closed_under_complement(self, sequence):
        # The defect in the register's history was ambiguity codes being
        # *deleted*. A symbol that complemented to nothing, or to something
        # outside the alphabet, would show up here.
        assert set(complement_iupac(sequence)) <= set(IUPAC_SYMBOLS)

    @given(dna)
    def test_every_ambiguity_code_survives_the_round_trip(self, sequence):
        assume(any(code in sequence for code in AMBIGUITY_CODES))
        returned = reverse_complement_iupac(reverse_complement_iupac(sequence))
        for code in AMBIGUITY_CODES:
            assert returned.count(code) == sequence.count(code)

    @given(dna)
    def test_complement_acts_on_each_base_independently(self, sequence):
        # Position-wise: the complement of a sequence is the sequence of the
        # complements. A table that depended on neighbouring bases, or an
        # off-by-one in a sliding implementation, would break this.
        assert complement_iupac(sequence) == "".join(complement_iupac(b) for b in sequence)


class TestNormalisation:
    @given(messy_dna)
    def test_normalising_twice_is_normalising_once(self, sequence):
        once = normalize_iupac_dna_or_none(sequence)
        assume(once is not None)
        assert normalize_iupac_dna(once) == once

    @given(messy_dna)
    def test_whitespace_never_changes_the_answer(self, sequence):
        once = normalize_iupac_dna_or_none(sequence)
        assume(once is not None)
        assert normalize_iupac_dna(sequence.replace(" ", "").replace("\t", "")) == once

    @given(dna)
    def test_case_never_changes_the_answer(self, sequence):
        assert normalize_iupac_dna(sequence.lower()) == sequence
        assert reverse_complement_iupac(sequence.lower()) == reverse_complement_iupac(sequence)

    @given(st.text(alphabet=" \t\n\r", min_size=0, max_size=8))
    def test_a_sequence_of_nothing_is_refused_rather_than_returned_empty(self, blank):
        # An empty result would quietly become a zero-length sequence and
        # every number counted from it would be counted from nothing.
        assert normalize_iupac_dna_or_none(blank) is None

    @given(st.text(min_size=1, max_size=40))
    def test_a_symbol_outside_the_alphabet_is_named_not_dropped(self, text):
        stripped = "".join(text.split()).upper()
        assume(stripped)
        assume(set(stripped) - set(IUPAC_SYMBOLS))
        result = normalize_iupac_dna_or_none(text)
        assert result is None, "an unsupported symbol must be refused, never silently removed"


class TestAgreementWithBiopython:
    """The services' own table against the one the rest of the program uses.

    ``sequence_utils.reverse_complement`` goes through Biopython, and the two
    are used side by side across the codebase, so a disagreement between them
    would be a disagreement inside one product.
    """

    @given(dna)
    def test_reverse_complement_matches(self, sequence):
        from cloneone.legacy.sequence_utils import reverse_complement

        assert reverse_complement_iupac(sequence) == reverse_complement(sequence)

    @given(dna)
    def test_gc_content_is_the_same_on_either_strand(self, sequence):
        # G pairs with C, so reading the other strand cannot change how much
        # of the duplex is G or C. This holds under the project's stated
        # convention of counting ambiguous bases in the denominator only.
        from cloneone.legacy.sequence_utils import gc_percent

        assert gc_percent(sequence) == gc_percent(reverse_complement_iupac(sequence))


class TestTranslation:
    @given(unambiguous_dna)
    @settings(max_examples=50)
    def test_the_protein_is_a_third_the_length_of_the_coding_sequence(self, sequence):
        from cloneone.legacy.sequence_utils import translate

        assert len(translate(sequence)) == len(sequence) // 3

    @given(unambiguous_dna, unambiguous_dna)
    @settings(max_examples=50)
    def test_translating_whole_codons_is_translating_them_separately(self, left, right):
        # Translation reads one codon at a time and carries nothing between
        # them, so splitting on a codon boundary must change nothing.
        from cloneone.legacy.sequence_utils import translate

        left = left[: len(left) - len(left) % 3]
        assume(left)
        assert translate(left + right) == translate(left) + translate(right)

    @given(unambiguous_dna, st.integers(min_value=0, max_value=2))
    @settings(max_examples=50)
    def test_reading_from_an_offset_is_translating_the_shifted_sequence(self, sequence, frame):
        from cloneone.legacy.sequence_utils import translate

        assert translate(sequence, frame=frame) == translate(sequence[frame:])

    @given(st.text(alphabet=UNAMBIGUOUS, min_size=3, max_size=3))
    def test_the_memoised_translator_agrees_with_biopython_on_every_codon(self, codon):
        # Exhaustively covered in tests/science/test_codon_translation_equivalence.py
        # across all 3,375 IUPAC codons and 11 genetic codes; this is the same
        # claim reached generatively, so a regression shows up in both places.
        from Bio.Seq import Seq

        from cloneone.services.codon_translation import translate_codon

        assert translate_codon(codon, 1) == str(Seq(codon).translate(table=1))


class TestTheAlphabetIsAgreedAcross:
    """Five modules define an IUPAC alphabet. Four must agree exactly.

    The fifth, ``cloneone/services/sequence_model.py``, deliberately differs:
    it is the sequence *editor's* alphabet and includes ``U``, because text
    pasted from a paper may be RNA. That is a real difference in purpose and
    not a drift, so it is asserted as a difference rather than smoothed over.
    """

    def test_the_four_dna_alphabets_are_the_same_fifteen_symbols(self):
        from cloneone.core.sequence import IUPAC_DNA as core
        from cloneone.legacy.sequence_utils import IUPAC_DNA as legacy
        from cloneone.services.plasmid_design import IUPAC_DNA as plasmid
        from cloneone.services.sequence_io import IUPAC_DNA as sequence_io

        expected = set(IUPAC_SYMBOLS)
        assert set(core) == expected
        assert set(sequence_io) == expected
        assert set(plasmid) == expected
        assert set(legacy) == expected
        assert len(expected) == 15

    def test_the_editor_alphabet_adds_uracil_and_nothing_else(self):
        from cloneone.services.sequence_model import IUPAC_DNA as editor

        assert set(editor) - set(IUPAC_SYMBOLS) == {"U"}
        assert set(IUPAC_SYMBOLS) - set(editor) == set()

    @given(st.text(alphabet="ACGTUNRYSWKMBDHV", min_size=1, max_size=60))
    def test_the_editor_reverse_complement_returns_uracil_as_thymine(self, sequence):
        """U is the one symbol that does not come back.

        The editor's table sends U to A and A to T, so a sequence containing U
        returns as DNA rather than as itself. That is the correct reading --
        the complement of RNA is DNA -- and it is why this property is stated
        with an exception rather than asserted flat. On anything without a U it
        is a plain involution.
        """
        from cloneone.services.sequence_model import reverse_complement as editor_rc

        returned = editor_rc(editor_rc(sequence))
        assert returned == sequence.replace("U", "T")
        if "U" not in sequence:
            assert returned == sequence

    @given(st.text(alphabet="acgtunryswkmbdhv", min_size=1, max_size=60))
    def test_the_editor_keeps_the_case_the_person_typed(self, sequence):
        # The editor shows the person their own sequence back, so its table
        # carries both cases rather than normalising. The services' table
        # upper-cases deliberately; these are different jobs.
        from cloneone.services.sequence_model import reverse_complement as editor_rc

        assert editor_rc(sequence).islower()
