"""Does a method refuse outside the range it was established for?

A model that returns a number for any input is the hardest kind to audit,
because nothing in the output says the input was out of range. Two of
CloneOne's melting-temperature rules were established for
oligonucleotides, and one of them keeps returning temperatures in the
eighties for a whole plasmid: the 500/length term goes to nothing and the
rest is just GC share, so the answer stays plausible while meaning
nothing.

These tests pin the refusals. They are not about whether the arithmetic
is right -- that is checked elsewhere -- but about whether the method
declines to answer where answering would mislead.
"""

from __future__ import annotations

import pytest

from cloneone.services import rna_structure
from cloneone.services.sequence_composition import (
    TM_LIMIT,
    WALLACE_LIMIT,
    melting_rows,
    salt_adjusted_tm,
    wallace_tm,
)

from . import reference_data as rd


def _long_dna() -> str:
    return rd.document(rd.PBR322).sequence


# -- melting temperature ---------------------------------------------------


@pytest.mark.parametrize("rule", [wallace_tm, salt_adjusted_tm])
def test_an_oligo_rule_refuses_a_whole_plasmid(rule):
    with pytest.raises(ValueError, match=f"{TM_LIMIT} bases or fewer"):
        rule(_long_dna())


@pytest.mark.parametrize("rule", [wallace_tm, salt_adjusted_tm])
def test_the_refusal_is_at_the_stated_boundary_and_not_before_it(rule):
    """Exactly at the limit is inside it; one base more is not."""

    sequence = "ACGT" * 200
    assert rule(sequence[:TM_LIMIT]) > 0
    with pytest.raises(ValueError):
        rule(sequence[: TM_LIMIT + 1])


def test_the_salt_adjusted_rule_would_otherwise_have_looked_plausible():
    """Why the guard is there rather than left to the reader's judgement.

    Without it this returns a number in the range a real melting
    temperature occupies, for a 4,361 bp circle. A reader has nothing to
    go on. Recomputed here from the formula so the test shows the hazard
    rather than asserting it in a comment.
    """

    import math

    from cloneone.services.sequence_composition import composition

    found = composition(_long_dna())
    unguarded = 81.5 + 16.6 * math.log10(0.05) + 0.41 * found.gc_percent - 500.0 / found.length
    assert 70.0 < unguarded < 95.0, (
        "the unguarded formula is meant to look like an ordinary melting "
        f"temperature; it gave {unguarded:.1f}"
    )
    with pytest.raises(ValueError):
        salt_adjusted_tm(_long_dna())


def test_the_wallace_rule_is_only_offered_where_it_applies():
    """Wallace's rule is for 14 bases or fewer, and the row says so."""

    short = melting_rows("ACGTACGTACGT")
    rules = [row["Rule"] for row in short]
    assert any("Wallace" in rule for rule in rules), rules

    longer = melting_rows("ACGT" * 10)
    assert len("ACGT" * 10) > WALLACE_LIMIT
    assert not any("Wallace" in row["Rule"] for row in longer)


def test_the_presentation_layer_explains_rather_than_raising():
    """A tool screen asking about a plasmid gets a sentence, not an error.

    The guard lives in the functions so no future caller can get a quiet
    wrong number, and ``melting_rows`` checks the length first so the
    screen still has something to display.
    """

    rows = melting_rows(_long_dna())
    assert len(rows) == 1
    assert rows[0]["Rule"] == "Not calculated"
    assert rows[0]["Tm (°C)"] == ""
    assert "melt in domains" in rows[0]["Note"]


def test_every_melting_row_names_the_rule_that_produced_it():
    """Two rules can disagree by degrees, so a bare number is not enough."""

    for sequence in ("ACGTACGTACGT", "ACGT" * 20, "GGGCCCAAATTTGGGCCC"):
        for row in melting_rows(sequence):
            assert row["Rule"].strip(), f"an unnamed melting rule for {sequence}"


# -- folding ---------------------------------------------------------------


def test_folding_refuses_a_sequence_longer_than_the_model_is_offered_for():
    with pytest.raises(ValueError, match=f"{rna_structure.MAX_LENGTH:,}"):
        rna_structure.fold("A" * (rna_structure.MAX_LENGTH + 1))


def test_the_folding_refusal_names_both_the_limit_and_the_input():
    """So the message is actionable rather than just a rejection."""

    too_long = rna_structure.MAX_LENGTH + 250
    with pytest.raises(ValueError) as problem:
        rna_structure.fold("A" * too_long)
    message = str(problem.value)
    assert f"{rna_structure.MAX_LENGTH:,}" in message
    assert f"{too_long:,}" in message


def test_the_folding_boundary_is_inclusive(monkeypatch):
    """The limit is a usable length; one base past it is not.

    The boundary is moved somewhere cheap to test it. Folding is cubic in
    the sequence length, so exercising this at the real 600-base limit
    costs a minute and a half of every suite run and proves nothing the
    comparison below does not: both sides of the guard are folded for
    real, at a length that takes milliseconds.
    """

    monkeypatch.setattr(rna_structure, "MAX_LENGTH", 40)
    assert rna_structure.fold("GC" * 20) is not None
    with pytest.raises(ValueError, match="40"):
        rna_structure.fold("GC" * 20 + "A")
