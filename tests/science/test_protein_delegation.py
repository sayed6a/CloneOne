"""Who computes the pI and the instability index, and what that makes testable.

`VALIDATION_STATUS.md` recorded the theoretical pI as `internally-tested` and
the instability index as **uncovered**, and `docs/audit/MASTER_AUDIT_REGISTER.md`
filed both as needing an external anchor (H-06, H-07). All four statements
misdescribed the situation in the same way: **CloneOne does not compute either
number.** `protein_analysis.py:210` calls Biopython's
`ProteinAnalysis.isoelectric_point()` and `:200` its `instability_index()`.

By `VALIDATION_STATUS.md`'s own definitions that makes both `delegated` --
"the calculation is performed by an established external program, not by
CloneOne. What is tested here is that CloneOne passes the right inputs, reports
the right conditions, and does not misattribute the method." That is the
standard already applied to Primer3, and it is what this file tests.

**What these tests are not.** They are not an external anchor and they are not
a cross-check. Comparing CloneOne's output against Biopython is comparing it
against the thing that produced it; the only failures it can catch are a
transcription error, a rounding error or a silent transformation on the way
out. Those are real failure modes and nothing was testing for them, but an
anchor against published ExPASy ProtParam values for a reference protein does
not exist here and is **still pending**. It is recorded as pending rather than
claimed, because transcribing ProtParam output from memory would invent the
ground truth the test exists to supply.

**What is genuinely CloneOne's own**, and therefore genuinely tested here: the
threshold at which the instability index is called unstable, and the
acidic/neutral/basic reading of the pI. Biopython supplies neither.
"""

from __future__ import annotations

import pytest
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from cloneone.services.protein_analysis import calculate_protein_properties

# Short, ordinary sequences. Nothing here depends on them being real proteins:
# the assertions are about which code produced a number, not about biology.
SEQUENCES = [
    "MAGKEFSRGSKRDLFEAKGLELLNLEKA",
    "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ",
    "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAM",
]


@pytest.fixture(params=SEQUENCES)
def pair(request):
    """One sequence, with CloneOne's properties and Biopython's own analysis."""
    sequence = request.param
    return sequence, calculate_protein_properties(sequence), ProteinAnalysis(sequence)


class TestTheNumbersAreBiopythons:
    def test_the_instability_index_is_biopythons_unchanged(self, pair):
        """Catches a transformation on the way out, which is the only thing a
        delegation check can catch. It is not evidence the index is correct."""
        _, properties, analysis = pair
        assert properties["instability_index"] == pytest.approx(
            analysis.instability_index(), abs=1e-6
        )

    def test_the_theoretical_pi_is_biopythons_unchanged(self, pair):
        _, properties, analysis = pair
        assert properties["theoretical_pi"] == pytest.approx(
            analysis.isoelectric_point(), abs=1e-6
        )

    def test_the_sequence_biopython_was_given_is_the_sequence_reported(self, pair):
        """"Passes the right inputs" is half of what `delegated` claims, and it
        is the half a wrapper gets wrong: cleaning, truncating or upper-casing
        between the input and the call."""
        sequence, properties, _ = pair
        assert properties["sequence"] == sequence
        assert properties["protein_length_aa"] == len(sequence)


class TestBiopythonReallyDoesUseGuruprasad:
    """`VALIDATION_STATUS.md` said Guruprasad's DIWV matrix "is not held in this
    repository in a form that could check it". It is: Biopython ships it, and
    Biopython is a declared dependency. That does not make an anchor possible --
    checking Biopython's result against Biopython's own table is circular, and
    this file does not do it -- but the stated reason for the gap was wrong and
    the correction belongs beside the claim."""

    def test_the_matrix_is_present_and_complete(self):
        from Bio.SeqUtils.ProtParamData import DIWV

        assert len(DIWV) == 20, "the DIWV matrix should cover the 20 standard residues"
        for residue, row in DIWV.items():
            assert len(row) == 20, f"{residue} has an incomplete dipeptide row"

    def test_the_index_is_computed_from_that_matrix(self):
        """Biopython's `instability_index` reads DIWV. Asserted on the source so
        the claim in this file's docstring is checkable rather than asserted."""
        import inspect

        source = inspect.getsource(ProteinAnalysis.instability_index)
        assert "DIWV" in source


class TestTheInterpretationIsCloneOnesOwn:
    """Biopython returns a number and stops. The threshold, and the sentence
    put beside it, are CloneOne's, so they are the part of this pair that a
    test here can hold to account."""

    def test_the_threshold_sentence_follows_the_index(self, pair):
        _, properties, _ = pair
        index = properties["instability_index"]
        reading = properties["instability_interpretation"]
        if index < 40:
            assert "stable" in reading.lower()
            assert "unstable" not in reading.lower()
        else:
            assert "unstable" in reading.lower()

    def test_the_threshold_is_forty_in_both_directions(self):
        """Both branches reached by construction. The two homopolymers were
        chosen by measuring, not by guessing: poly-alanine scores 9.75 and
        poly-glutamate 327.6. An earlier version of this test guessed
        poly-proline and poly-glutamine, which both score 197.53 -- the same
        side of the threshold, so it exercised one branch twice."""
        stable = calculate_protein_properties("A" * 40)
        unstable = calculate_protein_properties("E" * 40)
        assert stable["instability_index"] < 40
        assert unstable["instability_index"] >= 40
        assert "unstable" not in stable["instability_interpretation"].lower()
        assert "unstable" in unstable["instability_interpretation"].lower()

    def test_the_pi_reading_matches_the_number(self, pair):
        _, properties, _ = pair
        pi = properties["theoretical_pi"]
        reading = properties["value_interpretations"]["theoretical_pi"]
        if pi < 7:
            assert "Acidic" in reading
        elif pi > 7:
            assert "Basic" in reading
        else:
            assert "Neutral" in reading

    def test_the_pi_reading_is_reached_on_both_sides_of_seven(self):
        acidic = calculate_protein_properties("D" * 30)
        basic = calculate_protein_properties("K" * 30)
        assert acidic["theoretical_pi"] < 7 < basic["theoretical_pi"]
        assert "Acidic" in acidic["value_interpretations"]["theoretical_pi"]
        assert "Basic" in basic["value_interpretations"]["theoretical_pi"]


def test_the_method_is_attributed_to_guruprasad_and_not_to_cloneone():
    """The third thing `delegated` claims: that the method is not
    misattributed. The evidence record must name the published method."""
    properties = calculate_protein_properties(SEQUENCES[0])
    stated = properties["assumptions"]["instability_index"]
    assert "Dipeptide-composition estimate" in stated
    assert "not an experimental measurement" in stated
    # And the pI is not claimed to be a measurement either.
    ranges = properties["value_interpretations"]["ranges"]
    assert "sequence heuristic" in ranges
