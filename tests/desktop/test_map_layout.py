import math

import pytest

from cloneone.core.contracts import SequenceDocument
from cloneone.desktop.map_layout import (
    TYPE_COLOURS,
    FeatureSpan,
    circular_layout,
    colour_key,
    feature_label,
    feature_spans,
    linear_layout,
    map_label,
    normalised_site,
    site_pieces,
)


def span(start, end, *, label="f", parts=None, strand=1):
    return FeatureSpan(label, "cds", start, end, strand, parts or ((start, end),))


def test_type_colours_are_the_preview_palette():
    assert TYPE_COLOURS == {
        "cds": "#C76F1A",
        "promoter": "#2E8B57",
        "terminator": "#B83A3A",
        "origin": "#7B8290",
        "marker": "#6A4BB0",
        "tag": "#00807C",
        "regulator": "#3B6FB6",
        "site": "#A07A00",
        "primer": "#073B7C",
        "region": "#C2185B",
    }


def test_quarter_arc():
    (feature,) = circular_layout([span(0, 1000)], 4000)
    assert feature.segments == ((0.0, pytest.approx(math.pi / 2)),)


def test_origin_spanning_feature_has_two_segments():
    (feature,) = circular_layout([span(0, 4000, parts=((3900, 4000), (0, 100)))], 4000)
    assert len(feature.segments) == 2
    assert feature.segments[0][0] == pytest.approx(3900 / 4000 * 2 * math.pi)
    # The label sits at the middle of the arc, which is the origin (straight up).
    assert feature.label_y < 0 and abs(feature.label_x) < 60


def test_labels_keep_min_gap_per_side():
    features = circular_layout([span(i * 20, i * 20 + 10) for i in range(6)], 6000)
    ys = sorted(f.label_y for f in features if f.anchor == "start")
    assert len(ys) == 6
    assert all(b - a >= 17.0 - 1e-6 for a, b in zip(ys, ys[1:], strict=False))


def test_left_side_labels_anchor_at_end():
    (feature,) = circular_layout([span(2900, 3100)], 4000)
    assert feature.anchor == "end" and feature.label_x < 0


@pytest.mark.parametrize(
    "feature,key",
    [
        ({"type": "CDS", "label": "KanR"}, "marker"),
        ({"type": "CDS", "label": "AmpR"}, "marker"),
        ({"type": "CDS", "label": "TcR"}, "marker"),
        ({"type": "CDS", "qualifiers": {"product": ["neomycin resistance protein"]}}, "marker"),
        ({"type": "CDS", "label": "lacI"}, "regulator"),
        ({"type": "CDS", "label": "TetR"}, "regulator"),
        ({"type": "CDS", "label": "EGFP"}, "cds"),
        ({"type": "CDS", "label": "6xHis"}, "tag"),
        ({"type": "sig_peptide", "label": "PelB"}, "tag"),
        ({"type": "rep_origin", "label": "ori"}, "origin"),
        ({"type": "primer_bind", "label": "T7"}, "primer"),
        ({"type": "misc_feature", "label": "MCS"}, "site"),
        ({"type": "misc_feature", "label": "Multiple cloning site"}, "site"),
        ({"type": "misc_feature", "qualifiers": {"note": ["MCS"]}, "label": "MCS"}, "site"),
        # What the workbench writes when a site it found is annotated.
        ({"type": "restriction_site", "label": "EcoRI"}, "site"),
        ({"type": "promoter", "label": "T7 promoter"}, "promoter"),
        ({"type": "terminator", "label": "T7 terminator"}, "terminator"),
        ({"type": "protein_bind", "label": "lac operator"}, "region"),
    ],
)
def test_colour_keys(feature, key):
    assert colour_key(feature) == key


def test_feature_spans_skip_source_and_keep_parts():
    document = SequenceDocument(
        name="p",
        sequence="A" * 4000,
        topology="circular",
        features=[
            {"type": "source", "start": 0, "end": 4000, "strand": 1, "label": "", "parts": []},
            {
                "type": "CDS",
                "start": 0,
                "end": 4000,
                "strand": -1,
                "label": "",
                "qualifiers": {"gene": ["bla"]},
                "parts": [{"start": 3900, "end": 4000}, {"start": 0, "end": 100}],
            },
            {
                "type": "misc_feature",
                "start": 10,
                "end": 20,
                "strand": None,
                "label": "",
                "parts": [],
            },
        ],
    )
    spans = feature_spans(document)
    assert [(s.label, s.colour_key, s.strand, s.parts) for s in spans] == [
        ("bla", "marker", -1, ((3900, 4000), (0, 100))),
        ("misc_feature", "region", 0, ((10, 20),)),
    ]


def test_linear_lanes_do_not_overlap_labels():
    spans = [
        FeatureSpan("EGFP", "cds", 0, 720, 1, ((0, 720),)),
        FeatureSpan("Chromophore TYG", "region", 195, 204, 0, ((195, 204),)),
        FeatureSpan("EGFP_NdeI_F", "primer", 0, 21, 1, ((0, 21),)),
        FeatureSpan("EGFP_XhoI_R", "primer", 696, 720, -1, ((696, 720),)),
    ]
    layout = {f.span.label: f for f in linear_layout(spans, 720, width_px=800)}
    assert layout["EGFP"].lane == 0
    assert {layout[name].lane for name in ("Chromophore TYG", "EGFP_NdeI_F", "EGFP_XhoI_R")} == {1}
    assert layout["EGFP_XhoI_R"].label_right_aligned
    assert not layout["EGFP_NdeI_F"].label_right_aligned
    assert layout["EGFP"].x0 == 0.0 and layout["EGFP"].x1 == 1.0


def test_linear_overlapping_features_use_separate_lanes():
    spans = [span(0, 500, label="a"), span(100, 400, label="b"), span(200, 300, label="c")]
    lanes = sorted(f.lane for f in linear_layout(spans, 1000, width_px=800))
    assert lanes == [0, 1, 2]


# -- a map label is a name, not a description -----------------------------


def test_a_short_note_is_short_enough_to_draw():
    feature = {"type": "misc_feature", "qualifiers": {"note": ["echinomycin"]}}
    assert map_label(feature) == "echinomycin"
    assert feature_label(feature) == "echinomycin"


def test_a_label_that_is_a_sentence_is_not_drawn_on_the_map():
    """Parsers hand a record's /note over as the label; pBR322 is full of them."""

    feature = {
        "type": "misc_feature",
        "label": "Endo.Sce I cleavage site coordinated with site at base 146 (10)",
    }
    assert map_label(feature) == "misc_feature"
    # The record still says what it says, everywhere there is room for it.
    assert feature_label(feature).startswith("Endo.Sce I cleavage site")


def test_the_map_falls_back_to_a_name_the_record_already_holds():
    feature = {
        "type": "misc_binding",
        "label": "binds echinomycin at this site, see reference 12 for the assay",
        "qualifiers": {"bound_moiety": ["echinomycin"]},
    }
    assert map_label(feature) == "echinomycin"


def test_a_name_is_preferred_over_any_note():
    feature = {
        "type": "CDS",
        "qualifiers": {"gene": ["bla"], "note": ["ampicillin resistance, beta-lactamase"]},
    }
    assert feature_label(feature) == "bla"
    assert map_label(feature) == "bla"


def test_a_feature_with_nothing_to_go_on_is_called_by_its_type():
    assert feature_label({"type": "old_sequence"}) == "old_sequence"
    assert map_label({}) == "feature"


def test_the_spans_a_map_is_drawn_from_carry_the_short_name():
    document = SequenceDocument(
        name="p",
        sequence="ACGT" * 100,
        features=[
            {
                "type": "repeat_region",
                "label": "corresponds to one of the 38bp repeats found in Tn3",
                "start": 0,
                "end": 38,
                "strand": 1,
            }
        ],
    )
    (span,) = feature_spans(document)
    assert span.label == "repeat_region"


# -- restriction sites, including those that cross the origin ---------------


@pytest.mark.parametrize(
    ("start", "end", "length", "expected"),
    [
        (10, 16, 100, [(10, 16)]),  # an ordinary site
        (94, 100, 100, [(94, 100)]),  # one that ends on the last base
        (97, 103, 100, [(97, 100), (0, 3)]),  # one that crosses the origin
        (99, 105, 100, [(99, 100), (0, 5)]),  # one that crosses it almost whole
        (10, 10, 100, []),  # nothing to mark
    ],
)
def test_a_site_is_the_stretches_it_covers(start, end, length, expected):
    """A site that crosses the origin is two stretches, as a feature is."""

    assert site_pieces(start, end, length) == expected


@pytest.mark.parametrize(
    ("start", "end", "length", "expected"),
    [
        (10, 16, 100, (10, 16)),  # left alone
        (97, 103, 100, (97, 103)),  # the end is kept past the last base
        (-3, 3, 100, (97, 103)),  # a site given from before the origin
        (10, 10, 100, None),  # no span at all
        (0, 500, 100, (0, 100)),  # longer than the molecule, clipped to it
        (10, 16, 0, None),  # nothing to measure against
    ],
)
def test_a_site_is_held_with_its_end_unwrapped(start, end, length, expected):
    """The views need the unwrapped end to tell a wrapping site from a clipped one."""

    assert normalised_site(start, end, length) == expected
