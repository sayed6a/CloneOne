"""Internal Type IIS sites, and what survives an assembly across the origin.

Two things are pinned here, both raised in review of the Golden Gate path.

**The positions reach the user.** ``internal_sites`` has always returned 1-based
recognition starts, but both front ends printed only ``len()`` of them. A user
told "the insert contains 2 internal BsaI sites" cannot domesticate the part:
they need the bases. ``internal_site_rows`` carries position, strand and matched
sequence, and ``internal_site_notice`` renders one sentence that the web panel
and the desktop panel both use, so the two cannot drift apart in wording or in
the positions they name.

**The vector is scanned on its own topology.** This is the defect, not the
polish. The UI gate scanned the vector linearly while
:func:`golden_gate_design` scans it circularly, so a site spanning the origin of
a circular vector passed the gate and was then refused at design time with no
earlier warning. A circular plasmid has no end for a recognition site to fall
off, and the scan now says so.

The last test is the end-to-end case that had coordinate-level cover but no
whole-path cover: a GenBank feature written as ``join(last..end, 1..first)``
going in, through an insertion, and back out to GenBank still as one compound
location. That is the shape every real plasmid file takes for a feature over the
origin, and nothing asserted it survived the round trip.
"""

import io

from Bio import SeqIO

from cloneone.legacy.cloning_tools import golden_gate_design
from cloneone.legacy.golden_gate_tools import (
    describe_internal_sites,
    internal_site_notice,
    internal_site_rows,
    internal_sites,
)
from cloneone.legacy.sequence_utils import parse_genbank_bytes, reverse_complement
from cloneone.services.construct_validation import annotated_genbank

BSAI = "GGTCTC"
FILLER = "ATCAGCTTAACGGATCCAATGCAGTTACGA"


# -- positions, strands and the sentence both front ends print ---------------

def test_rows_name_every_site_on_both_strands():
    """A forward site and a reverse site, each with the bases that matched."""

    seq = "AAAA" + BSAI + "TTTT" + reverse_complement(BSAI) + "CCCC"
    rows = internal_site_rows(seq, "BsaI")

    assert [(r["position"], r["strand"]) for r in rows] == [(5, 1), (15, -1)]
    assert rows[0]["sequence"] == BSAI
    assert rows[1]["sequence"] == reverse_complement(BSAI)
    assert not any(r["wraps_origin"] for r in rows)


def test_rows_agree_with_the_bare_position_list():
    """The new rows do not move the positions the old helper reported."""

    seq = "AAAA" + BSAI + "TTTT" + reverse_complement(BSAI) + "CCCC"

    assert sorted({r["position"] for r in internal_site_rows(seq, "BsaI")}) == internal_sites(
        seq, "BsaI"
    )


def test_notice_states_the_positions_not_only_the_count():
    """The count alone is what the user could not act on."""

    seq = "AAAA" + BSAI + "TTTT" + reverse_complement(BSAI) + "CCCC"
    rows = internal_site_rows(seq, "BsaI")
    notice = internal_site_notice(rows, "BsaI", role="insert")

    assert "5 (+)" in notice
    assert "15 (\u2212)" in notice
    assert "domestication" in notice


def test_web_and_desktop_print_the_same_sentence():
    """Both panels call the one formatter, so parity is a property, not a habit.

    The two front ends previously held their own copies of these strings. A
    regression here means one of them has grown a private copy again.
    """

    import inspect

    from cloneone.desktop.tools import cds_cloning
    from cloneone.ui import workbench

    for module in (workbench, cds_cloning):
        source = inspect.getsource(module)
        assert "internal_site_notice" in source
        assert "does not automate domestication" not in source


def test_no_sites_yields_no_notice():
    rows = internal_site_rows(FILLER, "BsaI")

    assert rows == []
    assert internal_site_notice(rows, "BsaI", role="vector") == ""
    assert describe_internal_sites(rows) == ""


# -- the origin-spanning site the linear gate could not see ------------------

def test_circular_scan_finds_a_site_spanning_the_origin():
    """Split the recognition site across position 1; only the circular scan sees it.

    This is the case that reached the design refusal without a prior warning.
    """

    vector = BSAI[2:] + FILLER + BSAI[:2]

    assert internal_site_rows(vector, "BsaI") == []

    rows = internal_site_rows(vector, "BsaI", circular=True)
    assert len(rows) == 1
    assert rows[0]["wraps_origin"] is True
    assert rows[0]["position"] == len(vector) - 1
    assert "spanning the origin" in internal_site_notice(rows, "BsaI", role="vector")


def test_the_design_engine_refuses_what_the_circular_scan_reports():
    """The gate and the engine now answer the same question about the vector."""

    vector = BSAI[2:] + FILLER * 4 + BSAI[:2]
    insert = "ATGGGTACCAAACTGGAATTCCGTCAGTAA"

    assert internal_site_rows(vector, "BsaI", circular=True)

    result = golden_gate_design(vector, insert, 20, "AATG", "GCTT", enzyme="BsaI")
    assert result.success is False
    assert "Internal BsaI recognition sites" in result.message


# -- a GenBank feature over the origin, in and back out ----------------------

ORIGIN_SPANNING_GENBANK = """LOCUS       pTEST                     60 bp    DNA     circular SYN 01-JAN-2027
DEFINITION  Plasmid with a feature crossing the origin.
FEATURES             Location/Qualifiers
     source          1..60
                     /organism="synthetic construct"
     CDS             join(55..60,1..9)
                     /label="wrapped_cds"
                     /gene="wrapA"
ORIGIN
        1 atgggtaccaaactggaattccgtcagtaaatcagcttaacggatccaatgcagttacgt
//
"""


def _wrapped_feature(features):
    return next(f for f in features if f.get("label") == "wrapped_cds")


def test_genbank_origin_spanning_feature_is_read_as_two_ordered_parts():
    sequence, features, topology = parse_genbank_bytes(ORIGIN_SPANNING_GENBANK.encode())
    feature = _wrapped_feature(features)

    assert topology == "circular"
    assert len(sequence) == 60
    assert feature["is_compound"] is True
    # Biological order: the tail of the molecule, then the head across the origin.
    assert [(p["start"], p["end"]) for p in feature["parts"]] == [(54, 60), (0, 9)]


def test_origin_spanning_feature_survives_an_insertion_and_a_genbank_round_trip():
    """Import, insert ahead of the wrap, export, re-import: still one compound feature.

    The insertion sits inside the feature's head part, so both parts must move
    by the right amount and neither may be flattened into a single span. A
    feature reduced to ``1..69`` here would silently claim the inserted bases.
    """

    sequence, features, _ = parse_genbank_bytes(ORIGIN_SPANNING_GENBANK.encode())
    from cloneone.legacy.feature_tools import remap_features_for_replacement

    addition = "CCCCCCCCCC"
    mapped = remap_features_for_replacement(features, 4, 4, len(addition))
    new_sequence = sequence[:4] + addition + sequence[4:]

    feature = _wrapped_feature(mapped)
    assert len(feature["parts"]) == 2
    assert [(p["start"], p["end"]) for p in feature["parts"]] == [(64, 70), (0, 19)]

    exported = annotated_genbank(
        "wrapped_construct", new_sequence, mapped, topology="circular"
    )
    record = SeqIO.read(io.StringIO(exported), "genbank")
    written = next(f for f in record.features if f.qualifiers.get("label") == ["wrapped_cds"])

    assert len(written.location.parts) == 2
    assert written.qualifiers["gene"] == ["wrapA"]
    # The file itself, not Biopython's repr of it: a reader takes the join.
    assert "join(65..70,1..19)" in exported

    # And the file CloneOne wrote parses back to the same two parts.
    _, reparsed, topology = parse_genbank_bytes(exported.encode())
    assert topology == "circular"
    assert [(p["start"], p["end"]) for p in _wrapped_feature(reparsed)["parts"]] == [
        (64, 70),
        (0, 19),
    ]
