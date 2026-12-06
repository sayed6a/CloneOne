"""Proteins against the translations a curator deposited in GenBank.

pBR322 carries three annotated CDSs, and between them they cover the
three cases that break a translator:

* ``tet`` -- plus strand, ATG start. The ordinary case.
* ``bla`` -- **minus** strand. Tests that the coordinate convention and
  the reverse complement are applied in the right order; getting either
  wrong yields a plausible-looking protein that is not TEM-1.
* ``ROP`` -- plus strand, **GTG** start. In a bacterial CDS an
  alternative initiation codon still produces methionine, because the
  initiator tRNA carries formylmethionine whatever the codon reads. A
  translator that renders this one as valine is wrong about the protein.

The expected proteins are the ``/translation`` qualifiers from NCBI's own
record, so nothing here depends on a second implementation agreeing with
the first.
"""

from __future__ import annotations

import pytest

from cloneone.services.orf_analysis import OrfSettings, _six_frame_rows, analyze_orfs
from cloneone.services.sequence_model import reverse_complement, translate

from . import reference_data as rd

GENES = sorted(rd.coding_features(rd.PBR322))


@pytest.fixture(scope="module")
def pbr322():
    return rd.document(rd.PBR322)


@pytest.fixture(scope="module")
def orf_candidates(pbr322):
    envelope = analyze_orfs(pbr322, OrfSettings(genetic_code=11))
    return envelope.results["candidates"]


# -- the annotated coding sequences ----------------------------------------


@pytest.mark.parametrize("gene", GENES)
def test_orf_analysis_recovers_each_annotated_cds_exactly(gene, orf_candidates):
    """The protein, the interval and the strand all have to agree."""

    expected = rd.coding_features(rd.PBR322)[gene]
    matches = [
        candidate
        for candidate in orf_candidates
        if candidate["protein_sequence"] == expected["protein"]
    ]
    assert matches, f"no ORF candidate reproduces the deposited {gene} protein"
    candidate = matches[0]
    assert candidate["start"] == expected["start_0b"], (
        f"{gene} starts at 0-based {candidate['start']}, GenBank says {expected['start_0b']}"
    )
    assert candidate["end"] == expected["end_0b"], (
        f"{gene} ends at 0-based {candidate['end']}, GenBank says {expected['end_0b']}"
    )
    assert candidate["strand"] == expected["strand"]


@pytest.mark.parametrize("gene", GENES)
def test_the_reported_protein_length_matches_the_deposited_one(gene, orf_candidates):
    expected = rd.coding_features(rd.PBR322)[gene]
    candidate = next(c for c in orf_candidates if c["protein_sequence"] == expected["protein"])
    assert candidate["protein_length_aa"] == len(expected["protein"])
    # The CDS spans the stop codon; the protein does not include it.
    assert expected["end_0b"] - expected["start_0b"] == 3 * (len(expected["protein"]) + 1)


@pytest.mark.parametrize("gene", GENES)
def test_no_annotated_protein_contains_an_internal_stop(gene):
    """An internal stop means the frame or the strand is wrong."""

    assert "*" not in rd.coding_features(rd.PBR322)[gene]["protein"]


def test_bla_is_read_off_the_minus_strand(pbr322):
    """Slice, then reverse complement, then translate -- in that order.

    Translating the plus-strand slice instead is the classic error, so it
    is checked here to confirm it really does give the wrong answer and
    the test above is not passing by accident.
    """

    expected = rd.coding_features(rd.PBR322)["bla"]
    region = pbr322.sequence[expected["start_0b"] : expected["end_0b"]]

    correct = translate(reverse_complement(region), 11)
    assert correct.endswith("*")
    assert correct[:-1] == expected["protein"]

    wrong = translate(region, 11)
    assert wrong[:-1] != expected["protein"]
    assert "*" in wrong[:-1], (
        "the plus-strand reading of bla should be interrupted by stops; "
        "if it is not, this test has stopped proving anything"
    )


def test_tet_translates_straight_off_the_plus_strand(pbr322):
    expected = rd.coding_features(rd.PBR322)["tet"]
    region = pbr322.sequence[expected["start_0b"] : expected["end_0b"]]
    got = translate(region, 11)
    assert got[:-1] == expected["protein"]
    assert got.endswith("*")


# -- the initiation codon --------------------------------------------------


def test_rop_begins_at_gtg_and_still_starts_with_methionine(orf_candidates):
    """The case that distinguishes a CDS translator from a codon table."""

    expected = rd.coding_features(rd.PBR322)["ROP protein"]
    candidate = next(c for c in orf_candidates if c["protein_sequence"] == expected["protein"])
    assert candidate["start_codon"] == "GTG"
    assert candidate["protein_sequence"].startswith("M")
    assert expected["protein"].startswith("M")


def test_a_bare_codon_translation_does_not_invent_an_initiator(pbr322):
    """Deliberate, and the reason the two paths differ.

    ``translate`` is a codon table: it has no idea which codon a reader
    considers the start, so GTG is valine. ``analyze_orfs`` knows it has
    designated a start and applies the initiator rule. Both are right for
    what they are, and this pins the distinction so neither drifts into
    the other.
    """

    expected = rd.coding_features(rd.PBR322)["ROP protein"]
    region = pbr322.sequence[expected["start_0b"] : expected["end_0b"]]
    bare = translate(region, 11)
    assert bare.startswith("V")
    assert bare[1:-1] == expected["protein"][1:]
    assert bare[:-1] != expected["protein"]


def test_every_alternative_bacterial_start_is_accepted_as_a_start(pbr322):
    """Table 11's start set is wider than ATG, and ORF calling uses it."""

    from Bio.Data import CodonTable

    starts = set(CodonTable.unambiguous_dna_by_id[11].start_codons)
    for codon in rd.TABLE_11_ALTERNATIVE_STARTS:
        assert codon in starts, f"{codon} should be a table 11 start codon"


def test_restricting_to_atg_starts_loses_the_gtg_gene(pbr322):
    """Shows the policy setting actually changes the science."""

    from cloneone.services.orf_analysis import StartCodonPolicy

    expected = rd.coding_features(rd.PBR322)["ROP protein"]
    atg_only = analyze_orfs(
        pbr322,
        OrfSettings(genetic_code=11, start_codon_policy=StartCodonPolicy.ATG_ONLY),
    )
    proteins = {c["protein_sequence"] for c in atg_only.results["candidates"]}
    assert expected["protein"] not in proteins

    permissive = analyze_orfs(
        pbr322,
        OrfSettings(genetic_code=11, start_codon_policy=StartCodonPolicy.TABLE_STARTS),
    )
    assert expected["protein"] in {c["protein_sequence"] for c in permissive.results["candidates"]}


# -- the frame rows the reading view draws ---------------------------------


def test_six_frame_rows_do_not_force_an_initial_methionine(pbr322):
    """A six-frame scan has designated no start, so it must not claim one.

    Forcing M here would put a methionine at the left edge of every row
    in the reading view whether or not the DNA says so.
    """

    rows = _six_frame_rows(pbr322.sequence, 11)
    assert len(rows) == 6, "three frames each way"
    for row in rows:
        oriented = pbr322.sequence if row["strand"] == 1 else reverse_complement(pbr322.sequence)
        offset = row["frame_offset"]
        first_codon = oriented[offset : offset + 3]
        assert row["protein_sequence"][0] == translate(first_codon, 11), (
            f"frame {row['frame']} begins {first_codon}, which translates to "
            f"{translate(first_codon, 11)}, but the row reads "
            f"{row['protein_sequence'][0]}"
        )


def test_the_three_minus_strand_frames_read_the_reverse_complement(pbr322):
    """Offsets are counted along the reverse complement, not along the
    plus strand and then flipped. The two differ whenever the length is
    not a multiple of three, and pBR322's 4361 bp is not."""

    rows = {row["frame"]: row for row in _six_frame_rows(pbr322.sequence, 11)}
    flipped = reverse_complement(pbr322.sequence)
    for frame, offset in (("-1", 0), ("-2", 1), ("-3", 2)):
        expected = translate(flipped[offset:], 11)
        assert rows[frame]["protein_sequence"] == expected, f"frame {frame} disagrees"
    assert pbr322.length % 3 != 0, "pick a different molecule to make this point"
