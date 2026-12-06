"""pBR322 and pUC19 measured against their published maps.

These two molecules have been sequenced, mapped and re-mapped for forty
years, so their length, base composition and restriction sites are not
matters of opinion. If CloneOne disagrees with them, CloneOne is wrong.

The restriction checks are deliberately not a comparison against
Biopython, which is what ``restriction_mapping`` uses underneath and so
would only confirm that a wrapper forwards correctly. They compare
against coordinates from the published maps, and they independently
verify that each coordinate CloneOne reports actually lands on the
recognition sequence -- the check that catches an off-by-one, which no
amount of agreement about *how many* sites exist would reveal.
"""

from __future__ import annotations

import pytest

from cloneone.services.nucleic_thermodynamics import reverse_complement
from cloneone.services.restriction_mapping import POPULAR_ENZYMES, scan_restriction_sites
from cloneone.services.sequence_composition import composition

from . import reference_data as rd

PLASMIDS = (rd.PBR322, rd.PUC19)


def _enzyme_rows(name: str) -> dict[str, dict]:
    document = rd.document(name)
    envelope = scan_restriction_sites(document, POPULAR_ENZYMES)
    return {row["enzyme"]: row for row in envelope.results["enzyme_rows"]}


# -- the molecules themselves ----------------------------------------------


@pytest.mark.parametrize("name", PLASMIDS)
def test_length_matches_the_published_sequence(name):
    assert rd.document(name).length == rd.PUBLISHED_LENGTH[name]


@pytest.mark.parametrize("name", PLASMIDS)
def test_both_reference_plasmids_are_circular(name):
    assert rd.document(name).topology == "circular"


@pytest.mark.parametrize("name", PLASMIDS)
def test_gc_content_is_counted_correctly(name):
    """Checked against a plain count of the bases, not against ourselves."""

    sequence = rd.document(name).sequence
    measured = composition(sequence)
    expected_gc = 100.0 * (sequence.count("G") + sequence.count("C")) / len(sequence)
    assert measured.gc_percent == pytest.approx(expected_gc, abs=0.01)
    assert measured.gc_percent + measured.at_percent == pytest.approx(100.0, abs=0.01)
    assert measured.length == len(sequence)
    assert sum(measured.counts.values()) == len(sequence)
    assert measured.ambiguous == 0


def test_pbr322_base_composition_is_the_published_one():
    """pBR322 is about 54% GC; a wrong answer here means a wrong map."""

    measured = composition(rd.document(rd.PBR322).sequence)
    assert measured.gc_percent == pytest.approx(53.75, abs=0.05)


# -- restriction maps -------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "expected"),
    [(rd.PBR322, rd.PBR322_UNIQUE_SITES_1B), (rd.PUC19, rd.PUC19_UNIQUE_SITES_1B)],
)
def test_published_unique_cutters_are_found_once_at_the_published_position(name, expected):
    rows = _enzyme_rows(name)
    for enzyme, position in expected.items():
        row = rows[enzyme]
        assert row["count"] == 1, f"{enzyme} cuts {name} {row['count']} times, the map says once"
        assert row["cutting_class"] == "unique cutter"
        assert row["recognition_positions_1b"] == [position], (
            f"{enzyme} on {name}: CloneOne says {row['recognition_positions_1b']}, "
            f"the published map says {position}"
        )


def test_pbr322_lacks_the_sites_the_puc_vectors_were_built_to_add():
    rows = _enzyme_rows(rd.PBR322)
    for enzyme in rd.PBR322_NON_CUTTERS:
        row = rows[enzyme]
        assert row["count"] == 0, f"{enzyme} should not cut pBR322 at all"
        assert row["cutting_class"] == "non-cutter"
        assert row["recognition_positions_1b"] == []


def test_the_puc19_polylinker_comes_out_in_the_order_it_is_read_off_the_map():
    """Present and correctly ranked, 5' to 3' along the plus strand."""

    rows = _enzyme_rows(rd.PUC19)
    found = [
        (rows[enzyme]["recognition_positions_1b"][0], enzyme)
        for enzyme in rd.PUC19_POLYLINKER_ORDER
    ]
    assert [enzyme for _, enzyme in sorted(found)] == list(rd.PUC19_POLYLINKER_ORDER)


@pytest.mark.parametrize("name", PLASMIDS)
def test_every_reported_coordinate_lands_on_its_recognition_sequence(name):
    """The off-by-one guard.

    A site is read out of the sequence at the coordinate CloneOne gives
    for it and must spell the recognition sequence. Doubling the sequence
    handles a site that crosses the origin, where the reported end runs
    past the length of the molecule.

    Coordinates are always on the plus strand, so a non-palindromic
    enzyme that recognises the minus strand reads as the reverse
    complement of its site there. That is the whole reason the rows carry
    a strand.
    """

    document = rd.document(name)
    envelope = scan_restriction_sites(document, POPULAR_ENZYMES)
    doubled = document.sequence * 2
    sites = envelope.results["site_rows"]
    assert sites, "the scan found nothing to check"
    for site in sites:
        start = site["recognition_start_0b"]
        pattern = site["recognition_site"]
        wanted = pattern if site["strand"] == 1 else reverse_complement(pattern)
        read = doubled[start : start + len(pattern)]
        assert read == wanted, (
            f"{site['enzyme']} on {name} at 0-based {start} strand {site['strand']}: "
            f"the sequence reads {read}, the enzyme recognises {wanted}"
        )


@pytest.mark.parametrize("name", PLASMIDS)
def test_only_non_palindromic_enzymes_are_reported_on_the_minus_strand(name):
    """A palindromic site is its own reverse complement, so calling it a
    minus-strand hit would double-count every site in the map."""

    document = rd.document(name)
    envelope = scan_restriction_sites(document, POPULAR_ENZYMES)
    for site in envelope.results["site_rows"]:
        pattern = site["recognition_site"]
        palindromic = pattern == reverse_complement(pattern)
        if palindromic:
            assert site["strand"] == 1, (
                f"{site['enzyme']} recognises the palindrome {pattern}; "
                "it should not be reported on the minus strand"
            )
        assert site["strand"] in (1, -1)


@pytest.mark.parametrize("name", PLASMIDS)
def test_reported_site_ends_are_consistent_with_the_recognition_length(name):
    document = rd.document(name)
    envelope = scan_restriction_sites(document, POPULAR_ENZYMES)
    for site in envelope.results["site_rows"]:
        span = site["recognition_end_0b"] - site["recognition_start_0b"]
        assert span == len(site["recognition_site"]), (
            f"{site['enzyme']} spans {span} bases for a {len(site['recognition_site'])}-base site"
        )


def test_the_pbr322_ecori_site_is_reported_as_crossing_the_origin():
    """pBR322 numbering starts inside its EcoRI site, so the site runs
    4359-4364 on a 4361 bp circle. A tool that silently clipped it to the
    end of the sequence would lose the plasmid's one EcoRI site."""

    document = rd.document(rd.PBR322)
    envelope = scan_restriction_sites(document, [rd.PBR322_ORIGIN_CROSSING_ENZYME])
    sites = envelope.results["site_rows"]
    assert len(sites) == 1
    site = sites[0]
    assert site["wraps_origin"] is True
    assert site["recognition_start_0b"] == 4358
    assert site["recognition_end_0b"] > document.length, (
        "an origin-crossing site should report an end past the sequence length "
        "so the consumer knows to wrap"
    )
    doubled = document.sequence * 2
    assert doubled[site["recognition_start_0b"] : site["recognition_end_0b"]] == "GAATTC"


def test_a_circular_scan_finds_sites_a_linear_scan_misses():
    """The same molecule read linearly loses the origin-crossing site."""

    document = rd.document(rd.PBR322)
    circular = scan_restriction_sites(document, ["EcoRI"], topology="circular")
    linear = scan_restriction_sites(document, ["EcoRI"], topology="linear")
    assert circular.results["enzyme_rows"][0]["count"] == 1
    assert linear.results["enzyme_rows"][0]["count"] == 0


@pytest.mark.parametrize("name", PLASMIDS)
def test_the_scan_counts_add_up(name):
    rows = _enzyme_rows(name)
    document = rd.document(name)
    envelope = scan_restriction_sites(document, POPULAR_ENZYMES)
    counts = envelope.results["counts"]
    assert counts["all"] == len(rows)
    assert counts["unique"] == sum(row["count"] == 1 for row in rows.values())
    assert counts["non_cutters"] == sum(row["count"] == 0 for row in rows.values())
    assert counts["multiple"] == sum(row["count"] > 1 for row in rows.values())
    assert counts["unique"] + counts["multiple"] + counts["non_cutters"] == counts["all"]
