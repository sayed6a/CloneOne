"""The one module no test imported.

``transcript_matching`` finds the runs of exact sequence a transcript
shares with a genomic stretch, and its consumer reads those runs as
exons and the gaps between them as introns. So a block boundary here
becomes a splice junction there, and a block that splits in half becomes
an intron that does not exist.

Three faults were found by writing these tests, all in one line that
built the minus strand with a four-base translation table:

* an IUPAC ambiguity code was not complemented, so a genome carrying
  ``RY`` inside an exon matched as two blocks with a two-base gap, and
  the transcript model gained a fabricated splice junction;
* lowercase was reversed but never complemented, so a soft-masked
  genome -- which is how most assemblies are distributed -- matched
  nothing at all, on either strand;
* a wrapped FASTA body, newlines included, matched nothing either.

The consumer passes a ``SequenceDocument``, which upper-cases on
construction, so the second and third were unreachable through that
path. The first was not: ``exact_blocks`` is a public function and the
ambiguity codes reached it intact.
"""

from __future__ import annotations

import random
import subprocess

import pytest

from cloneone.services import transcript_matching
from cloneone.services.sequence_model import reverse_complement
from cloneone.services.transcript_matching import (
    MINIMUM_BLOCK_FLOOR,
    PROVENANCE,
    TIMEOUT_CEILING_S,
    exact_blocks,
)


def _random_dna(length: int, seed: int) -> str:
    generator = random.Random(seed)
    return "".join(generator.choice("ACGT") for _ in range(length))


def _other_base(base: str) -> str:
    """Any base that is not this one."""

    return next(candidate for candidate in "ACGT" if candidate != base.upper())


@pytest.fixture(scope="module")
def two_exon_locus():
    """A genome with two exons separated by an intron, and its transcript.

    Flanks and intron are random, so nothing matches the transcript except
    the exons. The two bases at the ends of the intron are then forced to
    differ from the bases the transcript carries across the same junction.
    Without that, the intron's first base matches the second exon's first
    base one time in four by chance, the block runs a base or two past the
    splice site, and the test is measuring the coincidence rather than the
    exon. Real splice sites are marked -- GT at the donor, AG at the
    acceptor -- but this module knows nothing of that, so the fixture only
    needs the junction to be unambiguous.
    """

    exon_one = _random_dna(60, 1)
    exon_two = _random_dna(60, 3)
    body = _random_dna(78, 2)
    intron = _other_base(exon_two[0]) + body + _other_base(exon_one[-1])
    left = _random_dna(40, 4)
    right = _random_dna(40, 5)
    genome = left + exon_one + intron + exon_two + right
    return {
        "genome": genome,
        "transcript": exon_one + exon_two,
        "exon_one_start": len(left),
        "exon_two_start": len(left) + len(exon_one) + len(intron),
        "exon_length": 60,
    }


def _best(results):
    """The strand with the most of the transcript covered."""

    return max(results, key=lambda item: item[0])


# -- what it is for --------------------------------------------------------


def test_the_exons_are_found_and_the_intron_is_not(two_exon_locus):
    covered, strand, blocks = _best(
        exact_blocks(two_exon_locus["genome"], two_exon_locus["transcript"])
    )
    assert covered == pytest.approx(1.0)
    assert strand == 1
    assert [block[2] for block in blocks] == [60, 60], "two exons, nothing else"
    assert blocks[0][0] == two_exon_locus["exon_one_start"]
    assert blocks[1][0] == two_exon_locus["exon_two_start"]


def test_the_blocks_are_contiguous_in_the_transcript(two_exon_locus):
    """The gap belongs to the genome, not to the transcript: that is what
    makes it an intron rather than a deletion."""

    _, _, blocks = _best(exact_blocks(two_exon_locus["genome"], two_exon_locus["transcript"]))
    transcript_starts = [block[1] for block in blocks]
    assert transcript_starts == [0, 60]
    genomic_gap = blocks[1][0] - (blocks[0][0] + blocks[0][2])
    assert genomic_gap == 80, "the intron is the gap between the genomic blocks"


def test_a_minus_strand_transcript_is_found_on_the_minus_strand(two_exon_locus):
    covered, strand, blocks = _best(
        exact_blocks(two_exon_locus["genome"], reverse_complement(two_exon_locus["transcript"]))
    )
    assert strand == -1
    assert covered == pytest.approx(1.0)
    assert [block[2] for block in blocks] == [60, 60]


def test_minus_strand_offsets_are_into_the_reverse_complement(two_exon_locus):
    """The caller converts these, so the convention has to hold.

    ``len(genome) - start - size`` must land on the plus-strand position
    of the same block.
    """

    genome = two_exon_locus["genome"]
    _, strand, blocks = _best(
        exact_blocks(genome, reverse_complement(two_exon_locus["transcript"]))
    )
    assert strand == -1
    plus_positions = sorted(len(genome) - block[0] - block[2] for block in blocks)
    assert plus_positions == [
        two_exon_locus["exon_one_start"],
        two_exon_locus["exon_two_start"],
    ]


def test_both_strands_are_always_reported(two_exon_locus):
    results = exact_blocks(two_exon_locus["genome"], two_exon_locus["transcript"])
    assert len(results) == 2
    assert sorted(item[1] for item in results) == [-1, 1]


def test_an_unrelated_transcript_covers_nothing(two_exon_locus):
    covered, _, blocks = _best(exact_blocks(two_exon_locus["genome"], _random_dna(120, 99)))
    assert covered == pytest.approx(0.0)
    assert blocks == []


def test_the_covered_share_is_matched_bases_over_transcript_length(two_exon_locus):
    """Half the transcript present reads as about half covered.

    The denominator is the transcript, not the genome: the question the
    number answers is how much of the transcript was accounted for.
    """

    genome = two_exon_locus["genome"]
    transcript = two_exon_locus["transcript"] + _random_dna(120, 77)
    covered, _, blocks = _best(exact_blocks(genome, transcript))
    assert covered == pytest.approx(sum(block[2] for block in blocks) / len(transcript))
    assert covered == pytest.approx(0.5, abs=0.05)


# -- the reverse complement that was wrong --------------------------------


def test_an_ambiguity_code_inside_an_exon_does_not_split_the_block():
    """The fault that invented a splice junction.

    With R left uncomplemented, a 62-base exon matched as two 30-base
    blocks with a two-base gap, and the consumer reads two blocks as two
    exons with an intron between them.
    """

    exon = _random_dna(30, 21) + "RY" + _random_dna(30, 22)
    genome = _random_dna(32, 23) + exon + _random_dna(32, 24)
    covered, strand, blocks = _best(exact_blocks(genome, reverse_complement(exon)))
    assert strand == -1
    assert len(blocks) == 1, f"the exon split into {len(blocks)} blocks"
    assert blocks[0][2] == len(exon)
    assert covered == pytest.approx(1.0)


@pytest.mark.parametrize("codes", ["RY", "KM", "BV", "DH", "SW", "NN"])
def test_every_ambiguity_pair_survives_the_minus_strand(codes):
    exon = _random_dna(20, 31) + codes + _random_dna(20, 32)
    genome = _random_dna(24, 33) + exon + _random_dna(24, 34)
    covered, strand, blocks = _best(exact_blocks(genome, reverse_complement(exon)))
    assert strand == -1, codes
    assert len(blocks) == 1, f"{codes} split the exon into {len(blocks)} blocks"
    assert covered == pytest.approx(1.0)


def test_a_soft_masked_genome_matches():
    """Repeat-masking says nothing about whether a base matches.

    Lowercase used to be reversed without being complemented, so a
    soft-masked genome matched nothing on either strand and the consumer
    reported no alignment for a perfect one.
    """

    exon = _random_dna(50, 41)
    genome = (_random_dna(32, 42) + exon + _random_dna(32, 43)).lower()
    covered, strand, blocks = _best(exact_blocks(genome, exon))
    assert covered == pytest.approx(1.0)
    assert strand == 1
    assert blocks[0][2] == 50


def test_case_does_not_change_the_answer():
    exon = _random_dna(50, 51)
    genome = _random_dna(32, 52) + exon + _random_dna(32, 53)
    plain = _best(exact_blocks(genome, exon))
    masked = _best(exact_blocks(genome.lower(), exon))
    mixed = _best(exact_blocks(genome, exon.lower()))
    assert plain[0] == masked[0] == mixed[0] == pytest.approx(1.0)
    assert plain[2] == masked[2] == mixed[2]


def test_a_wrapped_fasta_body_matches():
    """Sequence pasted from a file arrives with newlines in it."""

    exon = _random_dna(50, 61)
    genome = _random_dna(32, 62) + exon + _random_dna(32, 63)
    wrapped = "\n".join(genome[index : index + 60] for index in range(0, len(genome), 60))
    covered, _, blocks = _best(exact_blocks(wrapped, exon))
    assert covered == pytest.approx(1.0)
    assert blocks[0][0] == 32, "whitespace must not shift the coordinates"


# -- what it refuses ------------------------------------------------------


def test_a_block_floor_below_the_minimum_is_refused():
    with pytest.raises(ValueError, match=f"at least {MINIMUM_BLOCK_FLOOR} nt"):
        exact_blocks("ACGTACGTACGT", "ACGT", minimum_block_nt=MINIMUM_BLOCK_FLOOR - 1)


@pytest.mark.parametrize("blank", ["", "   ", "\n\t "])
def test_a_blank_transcript_is_refused(blank):
    """It used to divide by its length and fail inside the worker, which
    reported a resource limit instead of an empty transcript."""

    with pytest.raises(ValueError, match="needs a transcript"):
        exact_blocks("ACGTACGTACGT", blank)


@pytest.mark.parametrize("blank", ["", "   ", "\n\t "])
def test_a_blank_genome_is_refused(blank):
    with pytest.raises(ValueError, match="needs a genomic"):
        exact_blocks(blank, "ACGTACGTACGT")


def test_the_block_floor_is_honoured():
    """A shared run shorter than the floor is not a block."""

    shared = _random_dna(20, 71)
    genome = _random_dna(40, 72) + shared + _random_dna(40, 73)
    assert _best(exact_blocks(genome, shared, minimum_block_nt=20))[0] == pytest.approx(1.0)
    covered, _, blocks = _best(exact_blocks(genome, shared, minimum_block_nt=21))
    assert blocks == []
    assert covered == pytest.approx(0.0)


# -- what it says about itself --------------------------------------------


def test_it_declares_that_it_is_not_an_aligner():
    """The limitation that matters most: a mismatch and an intron are
    indistinguishable in its output."""

    assert PROVENANCE.evidence
    limits = " ".join(record.limitations for record in PROVENANCE.evidence)
    assert "not alignment" in limits
    assert "splice-aware" in limits


# -- when the worker does not come back -----------------------------------


class _FakeCompleted:
    def __init__(self, returncode: int, stdout: str = "") -> None:
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = ""


def test_a_timeout_is_reported_as_a_refusal_not_an_empty_result(monkeypatch):
    """An empty result would read as 'this transcript is not in this
    locus', which is a scientific claim the run did not make."""

    def explode(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd="worker", timeout=kwargs.get("timeout", 8))

    monkeypatch.setattr(transcript_matching.subprocess, "run", explode)
    with pytest.raises(ValueError, match="timed out"):
        exact_blocks("ACGTACGTACGT", "ACGTACGTACGT")


def test_a_worker_that_exceeds_its_resource_limit_is_reported(monkeypatch):
    """The address-space and CPU limits make the worker die rather than
    take the whole application down with it."""

    monkeypatch.setattr(transcript_matching.subprocess, "run", lambda *a, **k: _FakeCompleted(1))
    with pytest.raises(ValueError, match="resource limit"):
        exact_blocks("ACGTACGTACGT", "ACGTACGTACGT")


def test_the_requested_timeout_is_capped(monkeypatch):
    """A caller cannot ask the worker to run for an hour."""

    seen = {}

    def record(*args, **kwargs):
        seen["timeout"] = kwargs["timeout"]
        return _FakeCompleted(0, "[]")

    monkeypatch.setattr(transcript_matching.subprocess, "run", record)
    exact_blocks("ACGTACGTACGT", "ACGTACGTACGT", timeout_s=3600)
    assert seen["timeout"] == TIMEOUT_CEILING_S


def test_a_nonsensical_timeout_still_leaves_the_worker_a_second(monkeypatch):
    seen = {}

    def record(*args, **kwargs):
        seen["timeout"] = kwargs["timeout"]
        return _FakeCompleted(0, "[]")

    monkeypatch.setattr(transcript_matching.subprocess, "run", record)
    exact_blocks("ACGTACGTACGT", "ACGTACGTACGT", timeout_s=0)
    assert seen["timeout"] == 1
