"""The reading-frame check at a cloning junction."""

from cloneone.services.reading_frame import (
    IN_FRAME,
    NO_DRIVER,
    SHIFTED,
    UNVERIFIED,
    check_reading_frame,
    frame_bases,
    frame_rows,
)

RBS = "AAGGAG"
# A leader of eight whole codons, ending without a stop.
LEADER = "ATGAAATACCTGCTGCCGACCGCGGCG"
GENE = "ATGGCACAAGTCATTAATACCAACAGCCTCTCGCTGATCACCCAAAATAACATCAACAAGAACCAGTCCGCGCTGTCG"
BACKBONE = "GACT" * 40


def _construct(between: str) -> tuple[str, list[dict], int]:
    """A vector with RBS + leader, then `between`, then the gene."""

    prefix = BACKBONE + RBS + "AATT"
    sequence = prefix + LEADER + between + GENE + BACKBONE
    leader_start = len(prefix)
    gene_start = leader_start + len(LEADER) + len(between)
    features = [
        {
            "type": "RBS",
            "label": "RBS",
            "start": len(BACKBONE),
            "end": len(BACKBONE) + len(RBS),
            "strand": 1,
        },
        {
            "type": "CDS",
            "label": "pelB signal sequence",
            "start": leader_start,
            "end": leader_start + len(LEADER),
            "strand": 1,
        },
    ]
    return sequence, features, gene_start


def test_a_gene_that_continues_the_leaders_frame_is_in_frame():
    sequence, features, gene_start = _construct("CCC")  # one whole codon between
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    assert check.status == IN_FRAME
    assert check.bases_to_add == 0
    assert check.driver_label == "pelB signal sequence"
    assert check.rbs_label == "RBS"
    assert check.ok


def test_a_gene_one_base_out_of_frame_asks_for_two_bases():
    sequence, features, gene_start = _construct("CCCC")  # one base too many
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    assert check.status == SHIFTED
    assert (check.shift, check.bases_to_add) == (1, 2)
    assert not check.ok
    assert "2 base(s) at the junction" in check.messages[0]


def test_a_gene_two_bases_out_of_frame_asks_for_one_base():
    sequence, features, gene_start = _construct("CCCCC")
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    assert (check.shift, check.bases_to_add) == (2, 1)
    assert check.status == SHIFTED


def test_adding_the_bases_the_check_asks_for_puts_the_gene_back_in_frame():
    """The number it reports is the number that fixes it."""

    for between in ("C", "CC", "CCC", "CCCC", "CCCCC"):
        sequence, features, gene_start = _construct(between)
        first = check_reading_frame(
            sequence,
            features,
            insert_start=gene_start,
            insert_end=gene_start + len(GENE),
            gene_sequence=GENE,
        )
        fixed_between = between + frame_bases(first.bases_to_add)
        sequence, features, gene_start = _construct(fixed_between)
        second = check_reading_frame(
            sequence,
            features,
            insert_start=gene_start,
            insert_end=gene_start + len(GENE),
            gene_sequence=GENE,
        )
        assert second.status == IN_FRAME, between
        assert second.bases_to_add == 0


def test_the_gene_is_found_inside_the_fragment_the_digest_leaves():
    """The inserted fragment starts with the rest of the recognition site."""

    sequence, features, gene_start = _construct("CCC")
    fragment_start = gene_start - 5  # as a digest leaves "CATGG" before the gene
    check = check_reading_frame(
        sequence,
        features,
        insert_start=fragment_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    # Measured to the gene's own first base, not to the fragment's.
    assert check.status == IN_FRAME
    assert check.bases_to_add == 0


def test_a_stop_codon_before_the_gene_is_reported():
    sequence, features, gene_start = _construct("TAA")
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    assert check.stop_between_1b is not None
    assert not check.ok
    assert any("stop codon" in message for message in check.messages)


def test_without_a_leader_the_genes_own_atg_must_be_the_first_one():
    sequence = BACKBONE + RBS + "AATT" + GENE + BACKBONE
    gene_start = len(BACKBONE) + len(RBS) + 4
    features = [
        {
            "type": "RBS",
            "label": "RBS",
            "start": len(BACKBONE),
            "end": len(BACKBONE) + len(RBS),
            "strand": 1,
        }
    ]
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    assert check.status == NO_DRIVER
    assert check.first_atg_is_gene
    assert check.ok


def test_a_start_codon_the_restriction_site_contributes_is_named():
    """NcoI's CCATGG brings its own ATG; the report says where it is."""

    between = "CCATGG"
    sequence = BACKBONE + RBS + "AATT" + between + GENE + BACKBONE
    gene_start = len(BACKBONE) + len(RBS) + 4 + len(between)
    features = [
        {
            "type": "RBS",
            "label": "RBS",
            "start": len(BACKBONE),
            "end": len(BACKBONE) + len(RBS),
            "strand": 1,
        }
    ]
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
        junction_enzyme="NcoI",
    )
    assert not check.first_atg_is_gene
    assert any("not the gene's" in message for message in check.messages)


def test_a_cassette_on_the_minus_strand_is_read_in_its_own_direction():
    """pET-26b(+) annotates its expression cassette on the minus strand."""

    from sequence_utils import reverse_complement

    forward, features, gene_start = _construct("CCC")
    sequence = reverse_complement(forward)
    length = len(forward)
    flipped = [
        {
            "type": feature["type"],
            "label": feature["label"],
            "start": length - feature["end"],
            "end": length - feature["start"],
            "strand": -1,
        }
        for feature in features
    ]
    check = check_reading_frame(
        sequence,
        flipped,
        insert_start=length - (gene_start + len(GENE)),
        insert_end=length - gene_start,
        gene_sequence=reverse_complement(GENE),
    )
    assert check.strand == -1
    assert check.status == IN_FRAME
    assert check.bases_to_add == 0


def test_an_unplaceable_gene_is_reported_rather_than_guessed():
    check = check_reading_frame("ACGT" * 20, [], insert_start=None, insert_end=None)
    assert check.status == UNVERIFIED
    assert not check.ok
    assert "by hand" in check.messages[0]


def test_the_finding_is_offered_as_display_rows():
    sequence, features, gene_start = _construct("CCCC")
    check = check_reading_frame(
        sequence,
        features,
        insert_start=gene_start,
        insert_end=gene_start + len(GENE),
        gene_sequence=GENE,
    )
    rows = frame_rows(check)
    assert [row["Check"] for row in rows][:2] == ["Reading frame", "Translation driven by"]
    assert rows[-1] == {"Check": "Bases to add at the junction", "Finding": 2}


def test_the_filler_bases_add_no_stop_codon():
    assert frame_bases(0) == ""
    assert len(frame_bases(1)) == 1
    assert len(frame_bases(2)) == 2
    for count in (1, 2):
        assert "T" not in frame_bases(count)  # no TAA/TAG/TGA can start here
