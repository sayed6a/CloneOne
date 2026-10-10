"""A target that is not codon-aligned cannot carry in-frame terminal codons.

``preserve_reading_frame`` checked only the user/codon/linker additions, each of
which is a whole number of codons, so adding ATG and TAA around a target whose
length is not a multiple of three produced primers with an out-of-frame stop and
no warning at all.
"""
import pytest
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.services.primer_design import design_cloning_primers, validate_target_region

BODY = "GCTTTACGTGCAACGTTGCAAGCTTTACGTGCAACGTTGCAAGCTTTACGTGCAACGTTGC"


def design(target_length, *, start_control, stop_control, preserve=True):
    body = BODY[:target_length]
    sequence = "AAAA" + body + "AAAA"
    document = SequenceDocument("t", sequence, MoleculeType.DNA)
    region = validate_target_region(document, 5, 4 + len(body))
    envelope = design_cloning_primers(
        document, region,
        start_control=start_control, stop_control=stop_control,
        preserve_reading_frame=preserve,
    )
    return body, envelope


def frame_warnings(envelope):
    """Only the target-length warning; the addition-length one shares a phrase."""
    return [w for w in envelope.warnings if "annealing target is" in w]


def test_out_of_frame_target_with_added_start_and_stop_is_reported():
    body, envelope = design(61, start_control="Add ATG if absent", stop_control="Add TAA if absent")
    assert len(body) % 3 == 1
    warnings = frame_warnings(envelope)
    assert len(warnings) == 1
    assert "61 bases" in warnings[0]
    assert "start and stop codons cannot both be in frame" in warnings[0]

    # The product the primers build really does carry an out-of-frame stop.
    forward, reverse = envelope.results["primers"][0], envelope.results["primers"][1]
    forward_tail = forward["full_sequence"][: -len(forward["annealing_sequence"])]
    reverse_tail = reverse["full_sequence"][: -len(reverse["annealing_sequence"])]
    product = forward_tail + body + str(Seq(reverse_tail).reverse_complement())
    assert len(product) % 3 != 0
    assert not str(Seq(product[: len(product) - len(product) % 3]).translate()).endswith("*")


@pytest.mark.parametrize("start_control,stop_control,expected", [
    ("Add ATG if absent", "Preserve sequence", "the added start codon cannot be in frame"),
    ("Preserve sequence", "Add TAA if absent", "the added stop codon cannot be in frame"),
])
def test_a_single_added_codon_is_named_in_the_warning(start_control, stop_control, expected):
    _, envelope = design(61, start_control=start_control, stop_control=stop_control)
    warnings = frame_warnings(envelope)
    assert len(warnings) == 1
    assert expected in warnings[0]


def test_codon_aligned_target_is_not_warned_about():
    body, envelope = design(60, start_control="Add ATG if absent", stop_control="Add TAA if absent")
    assert len(body) % 3 == 0
    assert frame_warnings(envelope) == []


def test_no_added_codon_means_no_frame_claim_to_check():
    # Without a terminal codon the target length alone says nothing about frame,
    # so an out-of-frame length is not reported here.
    _, envelope = design(61, start_control="Preserve sequence", stop_control="Preserve sequence")
    assert frame_warnings(envelope) == []


def test_the_check_follows_the_preserve_reading_frame_setting():
    _, envelope = design(61, start_control="Add ATG if absent",
                         stop_control="Add TAA if absent", preserve=False)
    assert frame_warnings(envelope) == []


def test_existing_addition_length_warning_is_unaffected():
    body = BODY[:60]
    sequence = "AAAA" + body + "AAAA"
    document = SequenceDocument("t", sequence, MoleculeType.DNA)
    region = validate_target_region(document, 5, 4 + len(body))
    envelope = design_cloning_primers(
        document, region, forward_addition="AC", preserve_reading_frame=True,
    )
    assert any("not a multiple of three bases" in w for w in envelope.warnings)
    assert frame_warnings(envelope) == []
