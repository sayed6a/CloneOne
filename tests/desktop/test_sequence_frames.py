"""What the sequence view translates, and what it says is translated.

A frame establishes nothing on its own: every sequence reads as something in
all six of them. So no protein is drawn until a frame is asked for, and a
frame's residues are picked out only where a coding annotation on its strand
actually begins with a start codon in it. The five frames the annotations do
not answer for stay plain, which is how the reader sees which frame the insert
went in on.
"""

from __future__ import annotations

import pytest

from cloneone.desktop.tools.sequence_track import (
    FRAMES,
    SequenceTrackView,
    bar_direction,
    frame_orfs,
    is_coding_annotation,
)
from cloneone.legacy.sequence_utils import reverse_complement

# The note CloneOne writes on the insert it annotates from its ligation
# boundaries. The in-session flag does not survive GenBank; this does.
GOI_NOTE = (
    "GOI region derived from CloneOne ligation boundaries. CDS identity and genetic "
    "code were not supplied; add a known CDS annotation to establish coding integrity."
)

GENE = "ATG" + "AAAGAAGCTACC" * 8 + "TAA"
PLUS_CDS = "ATG" + "GAAACCGCTTCA" * 6 + "TGA"
GTG_CDS = "GTG" + "AAACCGGCTTCA" * 6 + "TGA"
FILLER = "TTACGGTTAACCGGATTACGGTTAACGGTTAG"
# The cassette reads on the minus strand, CATATG supplying the start codon,
# then the gene, its own stop, the XhoI site and a tag: pET-26b(+)'s shape.
CASSETTE = "AAGGAG" + "ATATACCA" + "CATATG" + GENE[3:] + "CTCGAG" + "CACCACCAC" + "TGA"
CONSTRUCT = (
    FILLER + reverse_complement(CASSETTE) + FILLER + PLUS_CDS + FILLER + GTG_CDS + FILLER
)

NDE = CONSTRUCT.find("CATATG")
# NdeI cuts CA^TATG, so the digested insert's boundary is two bases into the
# site and the start codon it supplies lies outside the annotation - the
# offset the owner's own construct has.
INSERT_END = NDE + 2
INSERT_START = CONSTRUCT.find(reverse_complement(GENE[3:-3]))
PLUS_AT = CONSTRUCT.find(PLUS_CDS)
GTG_AT = CONSTRUCT.find(GTG_CDS)

INSERT = {
    "type": "misc_feature",
    "label": "fimA_insert",
    "start": INSERT_START,
    "end": INSERT_END,
    "strand": -1,
    "qualifiers": {"note": [GOI_NOTE]},
}
STUB = {"type": "CDS", "label": "leader stub", "start": INSERT_END, "end": INSERT_END + 1,
        "strand": -1}
PROMOTER = {"type": "promoter", "label": "T7 promoter", "start": NDE + 20, "end": NDE + 40,
            "strand": -1}
PLUS_GENE = {"type": "CDS", "label": "plusGene", "start": PLUS_AT,
             "end": PLUS_AT + len(PLUS_CDS), "strand": 1}
GTG_GENE = {"type": "CDS", "label": "gtgGene", "start": GTG_AT, "end": GTG_AT + len(GTG_CDS),
            "strand": 1}
ORIGIN = {"type": "rep_origin", "label": "ori", "start": 0, "end": len(FILLER), "strand": 1}
FEATURES = [INSERT, STUB, PROMOTER, PLUS_GENE, GTG_GENE, ORIGIN]


def _reading(frame: str) -> tuple[int, int]:
    strand = -1 if frame.startswith("-") else 1
    offset = (int(frame[1]) - 1) % 3
    return (offset if strand == 1 else (len(CONSTRUCT) - offset) % 3), strand


def _runs(frame: str, features=FEATURES, sequence: str = CONSTRUCT):
    anchor, strand = _reading(frame)
    return frame_orfs(sequence, features, anchor, strand)


@pytest.fixture
def view(qtbot):
    widget = SequenceTrackView()
    qtbot.addWidget(widget)
    widget.resize(1200, 400)
    widget.show_construct(CONSTRUCT, FEATURES, focus_start=0, focus_end=0)
    return widget


# -- nothing is translated until a frame is asked for --------------------


def test_no_protein_is_drawn_until_a_frame_is_chosen(view):
    """The view used to translate frame +1 from base 0 whatever the record said.

    That protein agreed with no annotation and could not: it was a frame picked
    by where the view happened to open, not by anything in the construct.
    """

    assert view.frames_shown() == ()
    assert view.band._translation_height() == 0


def test_the_view_grows_only_for_the_frames_asked_for(view):
    """No room is kept for a protein row that is not drawn."""

    bare = view.band.height()
    view.set_frames_shown(["-3"])
    one = view.band.height()
    view.set_frames_shown(list(FRAMES))
    six = view.band.height()
    assert bare < one < six
    assert six - one == 5 * (one - bare)


# -- the insert's own frame, and only it ---------------------------------


def test_the_insert_is_picked_out_though_its_annotation_stops_short_of_the_atg():
    """The owner's case: the annotation ends at the NdeI cut, not at the ATG.

    Requiring the annotation's first codon to be the start codon would leave
    the one thing the reader is looking for unmarked.
    """

    frame = next(f for f in FRAMES if _runs(f) and f.startswith("-"))
    runs = _runs(frame)
    assert len(runs) == 1
    begin, end = runs[0]
    assert begin < INSERT_END <= end or begin <= INSERT_START
    # It is the gene, read from its methionine through its stop codon.
    assert reverse_complement(CONSTRUCT[begin:end]) == GENE
    # And the start codon it found lies outside the annotation, as it must.
    assert end > INSERT_END


def test_only_one_of_the_six_frames_claims_the_insert():
    """The point of the row: the reader sees which frame the insert went in on."""

    claiming = [
        frame
        for frame in FRAMES
        if any(reverse_complement(CONSTRUCT[a:b]) == GENE for a, b in _runs(frame))
    ]
    assert len(claiming) == 1


def test_a_plus_strand_gene_is_picked_out_in_its_own_frame():
    found = {frame: _runs(frame) for frame in FRAMES}
    hits = [
        (frame, runs)
        for frame, runs in found.items()
        if any(CONSTRUCT[a:b] == PLUS_CDS for a, b in runs)
    ]
    assert len(hits) == 1
    assert hits[0][0].startswith("+")


# -- what must never light up -------------------------------------------


@pytest.mark.parametrize(
    ("feature", "coding"),
    [
        (INSERT, True),       # CloneOne's own insert, a misc_feature
        (PLUS_GENE, True),
        (GTG_GENE, True),
        (PROMOTER, False),
        (ORIGIN, False),
        ({"type": "RBS", "start": 0, "end": 6}, False),
        ({"type": "misc_feature", "label": "MCS", "start": 0, "end": 6}, False),
        ({"type": "CDS", "cloneone_goi": True, "start": 0, "end": 6}, True),
    ],
)
def test_only_an_annotation_that_could_hold_a_frame_counts(feature, coding):
    assert is_coding_annotation(feature) is coding


def test_a_promoter_is_kept_as_an_annotation_and_never_highlighted():
    """It stays in the record; it just cannot vouch for a reading frame."""

    with_promoter = {frame: _runs(frame) for frame in FRAMES}
    without = {frame: _runs(frame, [f for f in FEATURES if f is not PROMOTER]) for frame in FRAMES}
    assert with_promoter == without


def test_a_gene_that_starts_at_gtg_stays_plain():
    """lacI and rop really do begin at GTG, so a methionine rule leaves them out."""

    assert not any(CONSTRUCT[a:b] == GTG_CDS for frame in FRAMES for a, b in _runs(frame))


def test_a_one_base_stub_does_not_claim_the_frame_running_through_it():
    """A digest leaves these behind; one must not annotate a whole gene."""

    only_stub = [f for f in FEATURES if f is STUB]
    assert all(_runs(frame, only_stub) == [] for frame in FRAMES)


def test_one_run_is_reported_once_though_two_annotations_cover_it():
    """A gene and the CDS inside it both answer for the same frame."""

    pair = [INSERT, dict(INSERT, label="copy", type="CDS")]
    for frame in FRAMES:
        assert len(_runs(frame, pair)) == len(set(_runs(frame, pair))) <= 1


def test_a_start_codon_that_stops_at_once_does_not_light_a_long_gene():
    """Overlap is not agreement: two residues of a gene are not that gene."""

    # An ATG immediately followed by a stop, in another frame, right at a long
    # gene's own start. Without the both-ways test this lit up as the gene.
    spurious = "ATGTGA"
    sequence = CONSTRUCT[:PLUS_AT] + spurious + CONSTRUCT[PLUS_AT:]
    moved = dict(PLUS_GENE, start=PLUS_AT + len(spurious),
                 end=PLUS_AT + len(spurious) + len(PLUS_CDS))
    for frame in FRAMES:
        for begin, end in _runs(frame, [moved], sequence):
            assert end - begin > len(spurious), (frame, begin, end)


# -- the view keeps up with the construct --------------------------------


def test_removing_the_annotation_takes_the_highlight_with_it(view):
    frame = next(f for f in FRAMES if view.frame_runs(f) and f.startswith("-"))
    assert view.frame_runs(frame)
    view.update_annotations([f for f in FEATURES if f is not INSERT])
    assert view.frame_runs(frame) == []
    view.update_annotations(FEATURES)
    assert view.frame_runs(frame)


def test_a_different_genetic_code_is_read_again_not_remembered(view):
    frame = next(f for f in FRAMES if view.frame_runs(f) and f.startswith("-"))
    before = view.frame_runs(frame)
    view.set_genetic_code(2)
    # Table 2 reads AGA and AGG as stops, so the run cannot simply be the one
    # already worked out under table 1.
    assert view.frame_runs(frame) == frame_orfs(
        CONSTRUCT, FEATURES, *_reading(frame), code=2
    )
    view.set_genetic_code(1)
    assert view.frame_runs(frame) == before


def test_an_edit_makes_the_view_read_the_frames_again(view):
    frame = next(f for f in FRAMES if view.frame_runs(f) and f.startswith("-"))
    assert view.frame_runs(frame)
    # On the minus strand the start codon is the complement of CAT, so that is
    # what has to change; editing the ATG of CATATG would leave it standing.
    assert reverse_complement(CONSTRUCT[NDE : NDE + 3]) == "ATG"
    view.replace_sequence(CONSTRUCT[:NDE] + "GAT" + CONSTRUCT[NDE + 3 :])
    assert view.frame_runs(frame) == []


# -- annotations say which way they are read -----------------------------


@pytest.mark.parametrize(
    ("feature", "piece", "head"),
    [
        ({"strand": 1, "start": 10, "end": 40}, (10, 40), 1),
        ({"strand": -1, "start": 10, "end": 40}, (10, 40), -1),
        ({"start": 10, "end": 40}, (10, 40), 0),
        ({"strand": 0, "start": 10, "end": 40}, (10, 40), 0),
    ],
)
def test_an_annotation_is_pointed_the_way_it_is_read(feature, piece, head):
    assert bar_direction(feature, *piece) == head


@pytest.mark.parametrize("strand", [1, -1])
def test_an_annotation_across_the_origin_gets_one_head_at_its_3_prime_end(strand):
    """Pieces are held in reading order, so the last of them carries the head."""

    pieces = [{"start": 90, "end": 100}, {"start": 0, "end": 5}]
    feature = {"strand": strand, "parts": pieces}
    heads = [bar_direction(feature, p["start"], p["end"]) for p in pieces]
    assert heads == [0, strand]


# -- the status line says no more than the view does ---------------------


def test_the_status_line_names_no_residue_until_a_frame_is_chosen(view):
    """One letter from an unchosen frame is the same claim, no truer for being short."""

    assert view.caret_residue() == ""
    assert "(" not in view.position_label.text()


def test_the_status_line_names_the_frame_it_read(view):
    """Which frame a residue came from is half of what the residue means."""

    view.set_frames_shown(["+1"])
    view.set_caret(0)
    assert view.caret_residue().startswith("+1 ")
    view.set_frames_shown(["-1"])
    assert not view.caret_residue().startswith("+1 ")
