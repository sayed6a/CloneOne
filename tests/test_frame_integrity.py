"""The reading-frame integrity check, on constructs that already exist.

The constructs here are built the way the cloning stage builds them — a
pET-26b(+)-like vector with a ribosome binding site and a pelB signal
peptide, cut at one site or another — so that the check is asked the
question the bench asks: is this gene translated as the gene that went in?
"""

from cloneone.services.frame_integrity import (
    GENE_NOT_FOUND,
    INTACT,
    NO_START,
    SHIFTED,
    STOP_BEFORE_GENE,
    check_frame_integrity,
    integrity_rows,
    suggested_filler,
)

# pelB, as pET-26b(+) encodes it, and a gene to clone behind it.
PELB_DNA = "ATGAAATACCTGCTGCCGACCGCTGCTGCTGGTCTGCTGCTCCTCGCTGCCCAGCCGGCGATGGCC"
RBS = "AAGGAGATATACAT"[:8]  # the Shine-Dalgarno core of the pET T7 leader
GENE = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGG"
    "TATAAATGGGCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCTGA"
)
UPSTREAM = "GACTGACTGACTGACTGACTGACT"
DOWNSTREAM = "AAGCTT" + "TTAGTTAGTTAGTTAG"


def _construct(between: str, *, with_pelb: bool = True, gene: str = GENE) -> tuple[str, list]:
    """A construct: upstream, RBS, (pelB), the junction bases, then the gene."""

    parts = [UPSTREAM, "AGGAGG", "TTTT"]
    rbs_start = len(UPSTREAM)
    sequence = "".join(parts)
    features = [
        {"type": "RBS", "label": "RBS", "start": rbs_start, "end": rbs_start + 6, "strand": 1}
    ]
    if with_pelb:
        features.append(
            {
                "type": "sig_peptide",
                "label": "pelB signal peptide",
                "start": len(sequence),
                "end": len(sequence) + len(PELB_DNA),
                "strand": 1,
            }
        )
        sequence += PELB_DNA
    sequence += between
    gene_start = len(sequence)
    sequence += gene + DOWNSTREAM
    features.append(
        {
            "type": "CDS",
            "label": "GOI",
            "start": gene_start,
            "end": gene_start + len(gene),
            "strand": 1,
            "cloneone_goi": True,
        }
    )
    return sequence, features


def test_a_gene_in_frame_behind_pelb_is_read_as_itself():
    """Whole codons between the signal peptide and the gene: nothing wrong."""

    sequence, features = _construct("GGGCCC")
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    assert check.status == INTACT
    assert check.ok
    assert check.shift == 0
    assert check.bases_to_add == 0
    assert check.gene_protein_found
    assert check.stop_before_gene is None
    # The signal peptide is named and read in frame.
    assert [element.name for element in check.elements] == ["pelB signal peptide"]
    assert check.elements[0].in_frame


def test_an_ncoi_junction_that_breaks_the_frame_is_reported_with_its_remedy():
    """CCATGG leaves the gene out of pelB's frame; the check says by how much."""

    sequence, features = _construct("CCATGG" + "T")  # site plus one stray base
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    assert check.status == SHIFTED
    assert not check.ok
    assert check.shift in (1, 2)
    assert check.bases_to_add == (3 - check.shift) % 3
    assert not check.gene_protein_found
    assert any("out of the frame" in note for note in check.findings)
    assert any("base(s) between the cloning site" in note for note in check.advice)


def test_the_remedy_it_names_is_the_one_that_works():
    """Adding the bases it asks for, and only those, makes the gene read."""

    sequence, features = _construct("CCATGG" + "T")
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    filler = suggested_filler(sequence, check.gene_start, check.bases_to_add)
    assert len(filler) == check.bases_to_add
    assert filler and filler in check.advice[0]
    fixed_sequence, fixed_features = _construct("CCATGG" + "T" + filler)
    fixed = check_frame_integrity(fixed_sequence, fixed_features, gene_sequence=GENE)
    assert fixed.status == INTACT
    assert fixed.ok
    # "AA" here would read as a stop codon with the T before it, so the bases
    # it names are chosen, not assumed.
    stopped_sequence, stopped_features = _construct("CCATGG" + "T" + "A" * check.bases_to_add)
    stopped = check_frame_integrity(stopped_sequence, stopped_features, gene_sequence=GENE)
    assert stopped.status == STOP_BEFORE_GENE


def test_two_cloning_sites_are_not_given_the_same_answer():
    """NdeI supplies the start codon; NcoI leaves one of its own in the way.

    The owner's case: the same gene into pET-26b(+) at NdeI and at NcoI must
    not read alike, because the constructs are not alike.
    """

    ndei, ndei_features = _construct("", with_pelb=False)  # CATATG supplies the ATG
    ncoi, ncoi_features = _construct("CCATGG" + "T")
    first = check_frame_integrity(ndei, ndei_features, gene_sequence=GENE)
    second = check_frame_integrity(ncoi, ncoi_features, gene_sequence=GENE)
    assert first.status != second.status
    assert first.ok and not second.ok
    # Without pelB the gene's own ATG is where translation begins.
    assert first.start == first.gene_start
    assert second.start is not None and second.start < second.gene_start


def test_a_stop_codon_before_the_gene_ends_it_there():
    sequence, features = _construct("TGA")
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    assert check.status == STOP_BEFORE_GENE
    assert check.stop_before_gene is not None
    assert not check.gene_protein_found
    assert any("Translation ends before the gene" in note for note in check.findings)


def test_the_binding_site_spacing_is_reported_when_it_is_unworkable():
    """A start codon far from the binding site is said to be far from it."""

    close, close_features = _construct("GGGCCC")
    near = check_frame_integrity(close, close_features, gene_sequence=GENE)
    assert near.spacing is not None
    far_sequence = close.replace("AGGAGG" + "TTTT", "AGGAGG" + "TTTT" * 12, 1)
    far = check_frame_integrity(far_sequence, [], gene_sequence=GENE)
    assert far.spacing is None or far.spacing > near.spacing


def test_a_construct_with_no_start_codon_says_so():
    gene = GENE[3:]  # a gene whose own ATG was removed, cloned behind nothing
    sequence, features = _construct("", with_pelb=False, gene=gene)
    sequence = sequence.replace("ATG", "AAG")
    check = check_frame_integrity(sequence, features, gene_sequence=gene.replace("ATG", "AAG"))
    assert check.status in (NO_START, GENE_NOT_FOUND)


def test_a_gene_that_is_not_in_the_construct_is_not_guessed_at():
    sequence, _features = _construct("GGGCCC")
    check = check_frame_integrity(sequence, [], gene_sequence="ACGT" * 40)
    assert check.status == GENE_NOT_FOUND
    assert not check.ok
    assert check.findings and "not found" in check.findings[0]


def test_a_his_tag_after_the_gene_needs_the_stop_codon_gone():
    """A C-terminal tag is only reached when the gene does not stop first."""

    tag = "CACCACCACCACCACCAC"
    sequence, features = _construct("GGGCCC")
    tag_start = len(sequence) - len(DOWNSTREAM)
    sequence = sequence[:tag_start] + tag + sequence[tag_start:]
    features.append(
        {
            "type": "CDS",
            "label": "His6 tag",
            "start": tag_start,
            "end": tag_start + len(tag),
            "strand": 1,
        }
    )
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    assert any(element.after_gene and element.name == "His6 tag" for element in check.elements)
    # GENE ends in TGA, so the tag is not translated.
    assert any("ends translation before it" in note for note in check.findings)


def test_a_cassette_on_the_minus_strand_is_read_on_its_own_strand():
    from cloneone.services.frame_integrity import _reverse_complement

    sequence, features = _construct("GGGCCC")
    flipped = _reverse_complement(sequence)
    length = len(sequence)
    flipped_features = [
        {
            **feature,
            "start": length - int(feature["end"]),
            "end": length - int(feature["start"]),
            "strand": -1,
        }
        for feature in features
    ]
    check = check_frame_integrity(flipped, flipped_features, gene_sequence=GENE)
    assert check.strand == -1
    assert check.status == INTACT
    assert check.ok


def test_the_rows_say_what_was_read_and_where():
    sequence, features = _construct("GGGCCC")
    check = check_frame_integrity(sequence, features, gene_sequence=GENE)
    rows = integrity_rows(check)
    assert [row["What"] for row in rows][:2] == ["Ribosome binding site", "Start codon"]
    assert rows[-1]["What"] == "Protein from the start codon"
    assert "contains" in rows[-1]["Reading"]
    assert all(set(row) == {"What", "Where", "Reading"} for row in rows)


def test_the_check_changes_nothing_in_the_construct():
    """It reads; it never edits. The construct is the same afterwards."""

    sequence, features = _construct("CCATGG" + "T")
    before = sequence
    copies = [dict(feature) for feature in features]
    check_frame_integrity(sequence, features, gene_sequence=GENE)
    assert sequence == before
    assert [dict(feature) for feature in features] == copies
