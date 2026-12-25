import math
from io import BytesIO
from xml.etree import ElementTree

from PIL import Image

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.legacy.visualization import _centered_stroke_box, _plasmid_layout
from cloneone.services.plasmid_mapping import (
    map_png,
    map_svg,
    restriction_overlay_features,
    restriction_sites_within_mcs,
)


def _document() -> SequenceDocument:
    return SequenceDocument(
        name="pET-22b expression vector",
        sequence="A" * 5_000,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(method="test"),
    )


def test_mcs_filter_keeps_only_sites_inside_all_mcs_parts():
    features = [
        {
            "type": "misc_feature",
            "category": "MCS",
            "label": "MCS",
            "start": 100,
            "end": 260,
            "parts": [
                {"start": 100, "end": 160, "strand": 1},
                {"start": 220, "end": 260, "strand": 1},
            ],
        }
    ]
    sites = [
        {"enzyme": "EcoRI", "recognition_start_0b": 120},
        {"enzyme": "XhoI", "recognition_start_0b": 200},
        {"enzyme": "NotI", "recognition_start_0b": 240},
    ]
    filtered = restriction_sites_within_mcs(sites, features, sequence_length=500)
    assert [site["enzyme"] for site in filtered] == ["EcoRI", "NotI"]


def test_restriction_overlay_accepts_scanner_cut_boundary_labels():
    overlay = restriction_overlay_features(
        [
            {
                "enzyme": "EcoRI",
                "recognition_site": "GAATTC",
                "recognition_start_0b": 120,
                "cut_boundary_0b": 121,
                "cut_boundary": "after base 121",
            }
        ]
    )
    assert overlay[0]["label"] == "EcoRI (after base 121)"
    assert overlay[0]["cut_boundary_0b"] == 121


def test_linear_svg_reserves_a_title_band_above_readable_labels():
    document = _document()
    features = [
        {"type": "CDS", "label": "long expression cassette label", "start": 50, "end": 900, "strand": 1}
    ]
    svg = map_svg(document, features, topology="linear", title=document.name)
    root = ElementTree.fromstring(svg)
    texts = [element for element in root.iter() if element.tag.endswith("text")]
    title = next(element for element in texts if element.text == document.name)
    feature = next(element for element in texts if element.text == "long expression cassette label")
    assert float(title.attrib["y"]) < float(feature.attrib["y"])
    assert int(feature.attrib["font-size"]) >= 12


def test_circular_and_linear_png_keep_titles_and_labels_visible_at_600_dpi():
    document = _document()
    features = [
        {"type": "CDS", "label": "GOI", "start": 400, "end": 1_700, "strand": 1},
        {"type": "misc_feature", "category": "MCS", "label": "MCS", "start": 1_800, "end": 1_950},
    ]
    for topology in ("circular", "linear"):
        png = map_png(document, features, topology=topology, dpi=600, title=document.name)
        with Image.open(BytesIO(png)) as image:
            assert image.info["dpi"][0] >= 599
            assert image.getbbox() is not None
            assert image.width >= 4_000
            assert image.height >= 1_800


def test_pillow_feature_arc_is_centered_on_same_radius_as_arrow_and_label():
    layout = _plasmid_layout(
        5_000,
        [{"type": "CDS", "label": "external label long enough", "start": 500, "end": 1_500, "strand": 1}],
        width=760,
        height=620,
    )
    scale = 6.0
    radius = layout["radius"] * scale
    stroke_width = max(3, int(layout["feature_width"] * scale))
    box = _centered_stroke_box(
        layout["cx"] * scale,
        layout["cy"] * scale,
        radius,
        stroke_width,
    )
    visible_outer_radius = (box[2] - box[0]) / 2
    visible_inner_radius = visible_outer_radius - stroke_width
    assert math.isclose(
        (visible_outer_radius + visible_inner_radius) / 2,
        radius,
        abs_tol=0.5,
    )
