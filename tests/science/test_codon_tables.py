"""The genetic code, against NCBI's published tables.

CloneOne does not keep its own codon tables -- it reads them from
Biopython, and says so in the result it hands back. That is the right
choice, and it puts the genetic code outside CloneOne's control: a
dependency upgrade could change what a codon means without any CloneOne
code changing. These tests are the independent transcription that would
notice.
"""

from __future__ import annotations

import pytest

from cloneone.services.sequence_model import GENETIC_CODES, translate

from . import reference_data as rd


def test_the_codon_order_covers_every_codon_exactly_once():
    """A guard on the fixture itself, not on CloneOne."""

    assert len(rd.CODON_ORDER) == 64
    assert len(set(rd.CODON_ORDER)) == 64
    for table in rd.NCBI_TABLES.values():
        assert len(table) == 64


@pytest.mark.parametrize("table_id", sorted(rd.NCBI_TABLES))
def test_every_codon_translates_as_ncbi_publishes_it(table_id):
    expected = rd.NCBI_TABLES[table_id]
    for codon, residue in zip(rd.CODON_ORDER, expected, strict=True):
        got = translate(codon, table_id)
        assert got == residue, (
            f"table {table_id}, codon {codon}: CloneOne says {got!r}, NCBI says {residue!r}"
        )


@pytest.mark.parametrize("codon", sorted(rd.TABLE_2_DEPARTURES))
def test_the_mitochondrial_code_departs_from_the_standard_one_where_it_should(codon):
    """Whole-table equality could pass with two identical wrong tables.

    These four codons are what actually distinguishes the vertebrate
    mitochondrial code, so each is checked as a difference rather than as
    a value.
    """

    standard, mitochondrial = rd.TABLE_2_DEPARTURES[codon]
    assert translate(codon, 1) == standard
    assert translate(codon, 2) == mitochondrial
    assert translate(codon, 1) != translate(codon, 2)


def test_the_bacterial_code_assigns_codons_exactly_as_the_standard_code_does():
    """Table 11 differs from table 1 only in which codons may start a
    CDS, never in what a codon means."""

    for codon in rd.CODON_ORDER:
        assert translate(codon, 11) == translate(codon, 1), codon


def test_the_three_stop_codons_of_the_standard_code():
    for codon in ("TAA", "TAG", "TGA"):
        assert translate(codon, 1) == "*"
    assert translate("TGG", 1) == "W"
    assert translate("ATG", 1) == "M"


def test_an_unknown_genetic_code_is_refused_rather_than_guessed():
    with pytest.raises(ValueError, match="no NCBI genetic code"):
        translate("ATGATG", 99)


def test_every_offered_genetic_code_can_actually_translate():
    """The menu CloneOne shows must not contain a code it cannot use."""

    for table_id in GENETIC_CODES:
        assert translate("ATGTTTTAA", table_id), f"code {table_id} produced nothing"


def test_rna_input_is_read_as_dna():
    """U for T, so a transcript pasted in translates rather than failing."""

    assert translate("AUGUUUUAA", 1) == translate("ATGTTTTAA", 1) == "MF*"


def test_a_trailing_partial_codon_is_dropped_not_guessed():
    assert translate("ATGTTTA", 1) == "MF"
    assert translate("ATGTTTAC", 1) == "MF"
    assert translate("ATGTTTACG", 1) == "MFT"


def test_an_ambiguous_codon_becomes_an_unknown_residue():
    """N in, X out -- never a silently invented amino acid."""

    assert translate("ATGNNN", 1) == "MX"
    assert translate("ATGRYT", 1) == "MX"


def test_an_ambiguous_codon_is_resolved_where_it_can_only_mean_one_residue():
    """Leucine is CTN for every N, so CTN is L and not X.

    This was X until the phase-4 pass. Reporting X was safe and wrong: it
    discarded a residue the sequence actually determines, and the two
    other translators in the project resolved it, so the same DNA
    translated differently depending on which surface you were on.
    """

    assert translate("CTN", 1) == "L"
    assert translate("GGN", 1) == "G"
    assert translate("ACN", 1) == "T"
    assert translate("MGA", 1) == "R"


def test_a_determinate_ambiguous_stop_is_a_stop():
    """TAR is TAA or TAG, both stops; TRA is TAA or TGA, both stops."""

    assert translate("TAR", 1) == "*"
    assert translate("TRA", 1) == "*"


def test_an_ambiguous_codon_spanning_more_than_one_residue_is_still_x():
    """Resolution must not become guessing."""

    assert translate("NNN", 1) == "X"
    assert translate("RYA", 1) == "X"
    assert translate("TAN", 1) == "X"  # TAA/TAG stop, TAT/TAC tyrosine


def test_resolution_respects_the_genetic_code_asked_for():
    """AGR is arginine under the standard code and a stop under table 2."""

    assert translate("AGR", 1) == "R"
    assert translate("AGR", 2) == "*"
