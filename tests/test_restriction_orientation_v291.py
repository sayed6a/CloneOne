import pytest

from cloneone.legacy.cloning_workflow_tools import (
    _ligation_orientation,
    digest_restriction_plan,
    ligate_selected_restriction_fragment,
    prepare_insert_with_restriction_sites,
    restriction_digest_svg,
    restriction_rough_circle_svg,
    selected_fragment_ligation_check,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.restriction_tools import cut_positions, restriction_sites
from cloneone.legacy.sequence_utils import reverse_complement


def _goi():
    return "ATG" + "GAA" * 25 + "TAA"


def test_large_backbone_with_left_to_right_site_order_is_reoriented_not_rejected():
    # NdeI -> long backbone path -> XhoI. The largest physical fragment therefore
    # has stored start=NdeI/end=XhoI, the exact case that previously triggered the
    # false XhoI-vs-NdeI-style directional mismatch.
    vector = ENZYMES["NdeI"]["site"] + "G" * 500 + ENZYMES["XhoI"]["site"] + "T" * 20
    prepared = prepare_insert_with_restriction_sites(_goi(), "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    assert digest.success
    chosen = next(f for f in digest.vector_fragments if f["id"] == digest.recommended_fragment_id)
    assert chosen["start_enzyme"] == "NdeI"
    assert chosen["end_enzyme"] == "XhoI"
    ok, messages = selected_fragment_ligation_check(digest, chosen["id"])
    assert ok
    assert messages == []

    result = ligate_selected_restriction_fragment(digest, chosen["id"])
    assert result.success
    assert result.metadata["backbone_sequence_orientation"] == "reverse-complement"
    assert any("NdeI vector end ↔ NdeI GOI end" in note for note in result.notes)
    assert any("XhoI GOI end ↔ XhoI vector end" in note for note in result.notes)


def test_ligation_graphic_uses_double_stranded_junctions_not_pulsing_circle_markers():
    vector = "A" * 60 + ENZYMES["NdeI"]["site"] + "G" * 180 + ENZYMES["XhoI"]["site"] + "T" * 320
    prepared = prepare_insert_with_restriction_sites(_goi(), "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    svg = restriction_digest_svg(digest, digest.recommended_fragment_id, "ligation")
    assert "Ligation junction model" in svg
    assert "double-stranded DNA" in svg
    assert "5&#x27; overhang" in svg or "5' overhang" in svg
    assert "Left pair: NdeI ↔ NdeI" in svg
    assert "Right pair: XhoI ↔ XhoI" in svg
    assert "pulse" not in svg
    assert "Rough circular ligation" not in svg

    circle = restriction_rough_circle_svg(digest, digest.recommended_fragment_id)
    assert "secondary overview" in circle
    assert "<circle" in circle


def _gene_strand(sequence: str, goi: str) -> int:
    """Which strand of the construct carries the gene, as the molecule has it."""
    if goi in sequence:
        return 1
    if reverse_complement(goi) in sequence:
        return -1
    return 0


def _same_circle(built: str, expected: str) -> bool:
    """Is the built sequence the expected circular molecule, read from either strand?"""
    if len(built) != len(expected):
        return False
    return built in expected + expected or reverse_complement(built) in expected + expected


def _antiparallel_vector(left: str, right: str, stuffer: str = "TTAGGCATCAAGT"):
    """A vector numbered against its own cassette, the way pET-26b(+) is.

    The cassette reads left-site, stuffer, right-site in its own 5'→3'
    direction, but the plasmid stores the complementary strand, so the right
    site comes first in the stored numbering and the chosen backbone has to be
    flipped before the GOI can be written out forwards.
    """
    upstream = "GACCTTAGCAATCGGATTCAACGGTAGCCA"
    downstream = "TGGCAATCGGTTACCAAGTTGCAACGGTAT"
    filler = "ACTTGGCAATCGTTAGCCAATGGTTCAAGCTAACGGTTAACCGGATTACGGTTAACGGTTAG"
    cassette = upstream + ENZYMES[left]["site"] + stuffer + ENZYMES[right]["site"] + downstream
    return reverse_complement(cassette) + filler, upstream, downstream, filler


def test_a_flipped_backbone_still_rebuilds_both_recognition_sites():
    """The owner's case: a GOI into pET-26b(+) at NdeI and XhoI.

    Cutting the vector and the insert with the same enzyme leaves compatible
    ends, so ligation restores both recognition sequences.  The vector's stored
    strand runs against its cassette, which is the case that used to duplicate
    the NdeI overhang and delete the XhoI one, destroying both sites.
    """
    goi = _goi()
    vector, upstream, downstream, filler = _antiparallel_vector("NdeI", "XhoI")
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    assert digest.success, digest.message

    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success, result.message
    assert result.metadata["backbone_sequence_orientation"] == "reverse-complement"

    # Written out by hand: the stuffer between the sites is replaced by the GOI
    # and both recognition sequences are kept.
    expected = (
        reverse_complement(filler)
        + upstream
        + ENZYMES["NdeI"]["site"]
        + goi
        + ENZYMES["XhoI"]["site"]
        + downstream
    )
    assert _same_circle(result.sequence, expected)
    assert restriction_sites(result.sequence, "NdeI", True)
    assert restriction_sites(result.sequence, "XhoI", True)


@pytest.mark.parametrize(
    ("left", "right"),
    [
        ("NdeI", "XhoI"),  # 2-base and 4-base 5' overhangs, the owner's pair
        ("EcoRI", "HindIII"),  # two 4-base 5' overhangs
        ("PstI", "KpnI"),  # two 3' overhangs, cut the other way round
        ("NdeI", "PstI"),  # a 5' overhang against a 3' overhang
        ("ClaI", "SmaI"),  # a 5' overhang against a blunt end, cut together
        ("EcoRV", "SmaI"),  # two blunt ends, where every end is interchangeable
    ],
)
def test_no_overhang_is_lost_when_the_backbone_is_flipped(left, right):
    """Both sites survive whichever way round the two strands are cut."""
    goi = _goi()
    vector, upstream, downstream, filler = _antiparallel_vector(left, right)
    prepared = prepare_insert_with_restriction_sites(goi, left, right, "double")
    digest = digest_restriction_plan(vector, prepared, left, right, "double", True, [])
    assert digest.success, digest.message
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success, result.message
    assert result.metadata["backbone_sequence_orientation"] == "reverse-complement"

    expected = (
        reverse_complement(filler)
        + upstream
        + ENZYMES[left]["site"]
        + goi
        + ENZYMES[right]["site"]
        + downstream
    )
    assert len(result.sequence) == len(expected)
    assert _same_circle(result.sequence, expected)
    assert restriction_sites(result.sequence, left, True), f"{left} site was not rebuilt"
    assert restriction_sites(result.sequence, right, True), f"{right} site was not rebuilt"


def test_a_backbone_that_needs_no_flip_is_left_as_it_was():
    """The other orientation never had the fault, and still does not."""
    goi = _goi()
    upstream = "GACCTTAGCAATCGGATTCAACGGTAGCCA"
    downstream = "TGGCAATCGGTTACCAAGTTGCAACGGTAT"
    vector = (
        upstream
        + ENZYMES["NdeI"]["site"]
        + "TTAGGCATCAAGT"
        + ENZYMES["XhoI"]["site"]
        + downstream
    )
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success
    assert result.metadata["backbone_sequence_orientation"] == "forward"
    # This vector numbers its cassette forwards, so the gene reads forwards in
    # the construct too, and the GOI is annotated on the upper strand.
    assert result.metadata["insert_strand"] == 1
    assert _gene_strand(result.sequence, goi) == 1
    assert restriction_sites(result.sequence, "NdeI", True)
    assert restriction_sites(result.sequence, "XhoI", True)


def test_interchangeable_blunt_ends_are_paired_with_their_own_enzyme():
    """Blunt ends ligate any way round, so the engine has to choose well.

    Every blunt end is compatible with every other, so the first representation
    tried always ligates — and joining the backbone's SmaI end to the insert's
    EcoRV end abolishes both sites and inserts the GOI backwards.  Pairing each
    end with its own enzyme keeps both sites and the designed orientation, so
    that is what is chosen.
    """
    goi = _goi()
    vector = _antiparallel_vector("EcoRV", "SmaI")[0]
    prepared = prepare_insert_with_restriction_sites(goi, "EcoRV", "SmaI", "double")
    digest = digest_restriction_plan(vector, prepared, "EcoRV", "SmaI", "double", True, [])
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success, result.message
    # Pairing each end with its own enzyme keeps the gene one uninterrupted
    # run; the wrong pairing would splice it into the backbone the other way
    # round and it would not appear on either strand whole.
    assert _gene_strand(result.sequence, goi) == result.metadata["insert_strand"]
    assert restriction_sites(result.sequence, "EcoRV", True)
    assert restriction_sites(result.sequence, "SmaI", True)
    assert not any("do not write both" in note for note in result.notes)


def test_ends_that_rebuild_no_site_are_called_out():
    """A pairing that cannot write the sites back is reported, not passed over."""
    fragment = {"id": "V1", "sequence": "ACGT", "start_enzyme": "SalI", "end_enzyme": "SalI"}
    digest = digest_restriction_plan(
        _antiparallel_vector("XhoI", "NdeI")[0],
        prepare_insert_with_restriction_sites(_goi(), "XhoI", "NdeI", "double"),
        "XhoI",
        "NdeI",
        "double",
        True,
        [],
    )
    resolved = _ligation_orientation(fragment, digest)
    # SalI and XhoI both leave a TCGA overhang but are not the same site, and a
    # SalI end cannot pair with the NdeI end at all.
    assert not resolved["ok"]
    assert "Neither orientation" in resolved["messages"][0]


# -- the construct is numbered like the vector it was built from -----------


def _pet_like():
    """A vector numbered against its cassette, with features either side of the sites."""
    vector, upstream, downstream, filler = _antiparallel_vector("NdeI", "XhoI")
    features = [
        {"type": "rep_origin", "label": "ori", "start": 4, "end": 24, "strand": 1},
        {"type": "CDS", "label": "KanR", "start": 70, "end": 110, "strand": -1},
    ]
    return vector, features, upstream, downstream, filler


def test_the_construct_is_numbered_from_the_parent_vector():
    """A cloned plasmid is numbered like the vector it came from.

    Everything up to the insertion point keeps the vector's own coordinates,
    and what follows shifts by the change in size — which is what a cloned
    plasmid's map shows, and what makes a site or a feature findable where the
    vector's datasheet says it is.
    """
    goi = _goi()
    vector, features, _, _, _ = _pet_like()
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, features)
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success, result.message
    assert result.metadata["parent_numbering"] is True

    insertion = int(result.left_junction)
    assert result.sequence[:insertion] == vector[:insertion], (
        "the bases before the insertion are no longer the vector's own"
    )
    # The first cut is where the insert goes, so the vector's numbering runs
    # unbroken up to it.
    first_cut = min(
        cut_positions(vector, "NdeI", True)[0], cut_positions(vector, "XhoI", True)[0]
    )
    assert insertion == first_cut

    # A feature before the insertion keeps its coordinates exactly.
    ori = next(f for f in result.features if f["label"] == "ori")
    assert (ori["start"], ori["end"]) == (4, 24)
    # One after it moves by the change in size, and by nothing else.
    shift = len(result.sequence) - len(vector)
    kanr = next(f for f in result.features if f["label"] == "KanR")
    assert (kanr["start"], kanr["end"]) == (70 + shift, 110 + shift)
    assert kanr["strand"] == -1, "the vector's own strands are kept"


def test_neither_junction_is_left_sitting_on_the_origin():
    """Both junctions are inside the sequence, so neither site is split by base 1."""
    goi = _goi()
    vector, features, _, _, _ = _pet_like()
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, features)
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    length = len(result.sequence)
    assert 0 < result.left_junction < length
    assert 0 < result.right_junction < length
    # Both recognition sequences are whole, and found without reading round
    # the origin at all.
    assert restriction_sites(result.sequence, "NdeI", False)
    assert restriction_sites(result.sequence, "XhoI", False)


def test_a_backbone_without_the_vectors_first_base_says_so():
    """Nothing to inherit when the origin fell in the piece that was cut out.

    The construct is then numbered from the backbone's own first base, and the
    notes say which it is rather than implying the vector's numbering.
    """
    goi = _goi()
    # The vector's first base sits between the two sites, so it leaves with the
    # fragment that is discarded.
    vector = (
        "TTAGGCATCAAGT"
        + ENZYMES["XhoI"]["site"]
        + "GACCTTAGCAATCGGATTCAACGGTAGCCATGGCAATCGGTTACCAAGTTGCAACGGTAT"
        + ENZYMES["NdeI"]["site"]
        + "ACTTGGCAATCGTTAGCCAATGG"
    )
    prepared = prepare_insert_with_restriction_sites(goi, "NdeI", "XhoI", "double")
    digest = digest_restriction_plan(vector, prepared, "NdeI", "XhoI", "double", True, [])
    assert digest.success, digest.message
    backbone = next(
        f for f in digest.vector_fragments if f["id"] == digest.recommended_fragment_id
    )
    assert not any(start == 0 for start, _ in backbone["source_intervals"])
    result = ligate_selected_restriction_fragment(digest, digest.recommended_fragment_id)
    assert result.success, result.message
    assert result.metadata["parent_numbering"] is False
    assert any("cannot be inherited" in note for note in result.notes)
    assert restriction_sites(result.sequence, "NdeI", True)
    assert restriction_sites(result.sequence, "XhoI", True)
