"""The orientation question, asked of every cloning option and of RNA.

Restriction cloning takes its orientation from the cut ends: the engine works
out which strand the chosen pair of ends puts the payload on and says so. The
overlap and Type IIS engines place the payload wherever they are pointed, so
there the orientation is the designer's to choose, and these tests pin that the
choice reaches the molecule, the annotation and the checks alike.

Why it matters: a vector that numbers its backbone against its own expression
cassette, as every pET vector does, carries the gene on its lower strand.
Writing the payload forwards there points it away from the promoter.
"""

import pytest

from cloneone.legacy.cloning_tools import gibson_design, golden_gate_design, homology_design
from cloneone.legacy.cloning_workflow_tools import (
    digest_restriction_plan,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.sequence_utils import reverse_complement
from cloneone.services.construct_validation import finalize_construct, validate_rna_construct
from cloneone.services.feature_coordinates import extract_feature, sequence_occurrences
from cloneone.services.rna_expression import (
    assemble_rna_expression_cassette,
    name_rna_construct_features,
)

VECTOR = "ACGTTGCAATCGGATTCAACGGTAGCCAT" * 8
RNA_GENE = "GGCTTAATCCGGTTAACGGATTAAGCCGGTTAACCGGATTAAGCCTTAACGGATT"
PROMOTER = "TTGACAGCTAGCTCAGTCCTAGGTATAATACTAGT"
TERMINATOR = "AAAAAAACCGGTTAACCGGTTTTTTT"


def _cassette():
    """An RNA expression cassette: promoter, gene, terminator, all forward."""

    return assemble_rna_expression_cassette(
        name="sgRNA",
        rna_sequence=RNA_GENE,
        component_sequences={"promoter": PROMOTER, "terminator": TERMINATOR},
        required_components=[{"role": "promoter", "required": True}],
    )


def _antiparallel_vector(left: str, right: str, stuffer: str = "TTAGGCATCAAGT") -> str:
    """A vector numbered against its own cassette, the way pET-26b(+) is."""

    upstream = "GACCTTAGCAATCGGATTCAACGGTAGCCA"
    downstream = "TGGCAATCGGTTACCAAGTTGCAACGGTAT"
    filler = "ACTTGGCAATCGTTAGCCAATGGTTCAAGCTAACGGTTAACCGGATTACGGTTAACGGTTAG"
    cassette = upstream + ENZYMES[left]["site"] + stuffer + ENZYMES[right]["site"] + downstream
    return reverse_complement(cassette) + filler


def _engine(name):
    """Each assembly engine as one call taking only the payload and its strand."""

    return {
        "gibson": lambda body, strand: gibson_design(
            VECTOR, body, 100, 20, [], circular=True, strand=strand
        )[0],
        "homology": lambda body, strand: homology_design(
            VECTOR, body, 100, 40, [], circular=True, strand=strand
        )[0],
        "golden_gate": lambda body, strand: golden_gate_design(
            VECTOR, body, 100, "AATG", "GCTT", [], enzyme="BsaI", strand=strand
        ),
    }[name]


ENGINES = ("gibson", "homology", "golden_gate")


def _checks(result, payload):
    return {
        row["Check"]: row["Result"]
        for row in (result.metadata or {}).get("validation_findings", [])
    }


# -- the orientation reaches the molecule ---------------------------------


@pytest.mark.parametrize("name", ENGINES)
def test_a_reverse_payload_is_written_on_the_lower_strand(name):
    """Asked for the lower strand, the engine writes the payload there."""

    cassette = _cassette()
    result = _engine(name)(cassette.sequence, -1)
    assert result.success, result.message
    hits = sequence_occurrences(result.sequence, cassette.sequence, circular=True)
    assert [hit["strand"] for hit in hits] == [-1]
    # Not merely absent from the top strand: present exactly once, reversed.
    assert cassette.sequence not in result.sequence
    assert reverse_complement(cassette.sequence) in result.sequence


@pytest.mark.parametrize("name", ENGINES)
def test_the_supplied_sequence_is_never_altered(name):
    """Only the strand changes. Both orientations hold the same bases."""

    cassette = _cassette()
    engine = _engine(name)
    forward, reverse = engine(cassette.sequence, 1), engine(cassette.sequence, -1)
    assert forward.success and reverse.success
    assert len(forward.sequence) == len(reverse.sequence)
    assert forward.insert_segment == cassette.sequence
    assert reverse.insert_segment == reverse_complement(cassette.sequence)
    # The payload occupies the same interval either way round.
    assert (forward.left_junction, forward.right_junction) == (
        reverse.left_junction,
        reverse.right_junction,
    )


@pytest.mark.parametrize("name", ENGINES)
def test_forward_is_the_default_and_is_unchanged(name):
    """Callers that ask for nothing get exactly what they got before."""

    cassette = _cassette()
    engine = _engine(name)
    default = {
        "gibson": gibson_design(VECTOR, cassette.sequence, 100, 20, [], circular=True)[0],
        "homology": homology_design(VECTOR, cassette.sequence, 100, 40, [], circular=True)[0],
        "golden_gate": golden_gate_design(
            VECTOR, cassette.sequence, 100, "AATG", "GCTT", [], enzyme="BsaI"
        ),
    }[name]
    asked = engine(cassette.sequence, 1)
    assert default.success and asked.success
    assert default.sequence == asked.sequence
    assert default.metadata["parent_fingerprint"] == asked.metadata["parent_fingerprint"]


# -- the annotation and the checks agree with the molecule ----------------


@pytest.mark.parametrize("name", ENGINES)
def test_the_payload_annotation_names_the_strand_it_is_on(name):
    """A feature that claims the wrong strand annotates the wrong molecule."""

    cassette = _cassette()
    for strand in (1, -1):
        result = _engine(name)(cassette.sequence, strand)
        assert result.metadata["insert_strand"] == strand
        payload = [f for f in result.features if f.get("label") == "insert"]
        assert [f["strand"] for f in payload] == [strand]


@pytest.mark.parametrize("name", ENGINES)
def test_a_correct_reverse_construct_is_not_reported_as_a_failure(name):
    """The orientation check is against the design, not against 'forwards'."""

    cassette = _cassette()
    result = finalize_construct(_engine(name)(cassette.sequence, -1), cassette, circular=True)
    rows = _checks(result, cassette)
    assert rows["Exact payload copy count"] == "PASS"
    assert rows["Payload sequence orientation"] == "PASS"


@pytest.mark.parametrize("name", ENGINES)
def test_a_payload_pointed_the_wrong_way_still_fails(name):
    """The check has not been loosened into never failing.

    Reverse-complementing the payload by hand while asking the engine for the
    forward strand is the mistake the check exists to catch.
    """

    cassette = _cassette()
    result = _engine(name)(reverse_complement(cassette.sequence), 1)
    rows = _checks(finalize_construct(result, cassette, circular=True), cassette)
    assert rows["Payload sequence orientation"] == "FAIL"


@pytest.mark.parametrize("name", ENGINES)
def test_the_two_orientations_are_told_apart_by_their_fingerprint(name):
    """Two different designs must not record the same identity."""

    cassette = _cassette()
    engine = _engine(name)
    forward, reverse = engine(cassette.sequence, 1), engine(cassette.sequence, -1)
    assert (
        forward.metadata["parent_fingerprint"] != reverse.metadata["parent_fingerprint"]
    )


# -- the primers follow the strand being amplified ------------------------


@pytest.mark.parametrize(
    ("engine", "length"), [(gibson_design, 20), (homology_design, 40)]
)
def test_overlap_primers_anneal_to_the_strand_actually_written(engine, length):
    """A primer designed off the other strand would amplify nothing."""

    cassette = _cassette()
    for strand in (1, -1):
        result, forward, reverse = engine(
            VECTOR, cassette.sequence, 100, length, [], circular=True, strand=strand
        )
        body = cassette.sequence if strand == 1 else reverse_complement(cassette.sequence)
        metadata = result.metadata
        assert forward == metadata["left_overlap"] + body[:20]
        assert reverse == reverse_complement(metadata["right_overlap"]) + reverse_complement(
            body[-20:]
        )
        # The annealing halves sit on the payload as the construct holds it.
        assert body.startswith(forward[-20:])
        assert body.endswith(reverse_complement(reverse[-20:]))
        assert metadata["insert_fragment"] in result.sequence + result.sequence


def test_golden_gate_turns_the_payload_and_leaves_the_overhangs_alone():
    """The overhangs are the junctions with the vector, so they stay put."""

    cassette = _cassette()
    reverse = golden_gate_design(
        VECTOR, cassette.sequence, 100, "AATG", "GCTT", [], enzyme="BsaI", strand=-1
    )
    assert reverse.success, reverse.message
    assert reverse.metadata["left_overhang"] == "AATG"
    assert reverse.metadata["right_overhang"] == "GCTT"
    assert "AATG" + reverse_complement(cassette.sequence) + "GCTT" in reverse.sequence
    # The engine's own cleavage check still passes: the prepared payload is cut
    # to exactly the fragment the ligation needs.
    payload = reverse.metadata["payload_preparation"]
    assert payload["top_strand_fragment"] == "AATG" + reverse_complement(cassette.sequence)
    assert payload["right_overhang"] == "GCTT"


# -- the review page annotates the strand the gene is actually on --------


@pytest.mark.parametrize("name", ENGINES)
def test_the_review_page_annotates_the_gene_on_the_strand_it_is_on(name):
    """Final Cloned Annotation and Review reads the strand from the design.

    An annotation that claims the upper strand on a lower-strand gene points
    frame and translation at the wrong bases, so this checks the feature both
    names the right strand and reads back out as the gene that went in.
    """

    from cloneone.legacy.final_review_tools import metadata_auto_annotations

    goi = "ATGAAACGTTTAGGCATCAAGTGGTTCAACGGATTACCGGTTAACGGTTAACCGGTTAA"
    engine = _engine(name)
    for strand in (1, -1):
        result = engine(goi, strand)
        feature = next(
            f for f in metadata_auto_annotations(result, "fliC") if f.get("label") == "fliC"
        )
        assert feature["strand"] == strand
        assert extract_feature(result.sequence, feature)[0] == goi


# -- RNA: the architecture checks read the strand the cassette is on ------


@pytest.mark.parametrize("name", ENGINES)
def test_a_reverse_rna_cassette_still_reads_promoter_to_terminator(name):
    """Promoter, gene and terminator stay in transcription order when mirrored."""

    cassette = _cassette()
    result = finalize_construct(_engine(name)(cassette.sequence, -1), cassette, circular=True)
    rows = {row["Check"]: row["Result"] for row in validate_rna_construct(result, cassette)}
    assert rows["Finalized RNA cassette present"] == "PASS"
    assert rows["Promoter orientation"] == "PASS"
    assert rows["Terminator orientation"] == "PASS"
    assert rows["Transcription path"] == "PASS"

    # On the lower strand the parts are laid out back to front in the stored
    # numbering, and each one still reads out as the sequence that went in.
    mapped = {f["label"]: f for f in result.features if f.get("cloneone_payload_feature")}
    assert all(f["strand"] == -1 for f in mapped.values())
    assert mapped["RNA promoter"]["start"] > mapped["RNA transcription terminator"]["start"]
    assert extract_feature(result.sequence, mapped["RNA gene"])[0] == RNA_GENE
    assert extract_feature(result.sequence, mapped["RNA promoter"])[0] == PROMOTER


def test_rna_restriction_cloning_carries_the_fix_through_the_whole_chain():
    """The reported case, with an RNA cassette instead of a CDS.

    The restriction engine is told nothing about orientation: it works out from
    the cut ends that this vector takes the cassette on its lower strand, and
    every step after it follows that rather than assuming forwards.
    """

    cassette = _cassette()
    vector = _antiparallel_vector("NdeI", "XhoI")
    prepared = prepare_insert_with_restriction_sites(cassette.sequence, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    assert digest.success, digest.message

    ligated = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert ligated.success, ligated.message
    assert ligated.metadata["insert_strand"] == -1
    assert ligated.metadata["parent_numbering"] is True

    result = finalize_construct(ligated, cassette, circular=True)
    rows = _checks(result, cassette)
    assert rows["Exact payload copy count"] == "PASS"
    assert rows["Payload sequence orientation"] == "PASS"
    assert result.metadata["payload_location"]["strand"] == -1

    checks = {row["Check"]: row["Result"] for row in validate_rna_construct(result, cassette)}
    assert checks["Promoter orientation"] == "PASS"
    assert checks["Terminator orientation"] == "PASS"
    assert checks["Transcription path"] == "PASS"

    # The cassette keeps its own identity on the construct, as the RNA page
    # names it, and reads out as the RNA that was designed.
    name_rna_construct_features(result, cassette)
    gene = next(f for f in result.features if f.get("feature_id") == "rna-cassette-rna_gene")
    assert gene["strand"] == -1
    assert extract_feature(result.sequence, gene)[0] == RNA_GENE
