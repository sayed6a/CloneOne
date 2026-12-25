from io import BytesIO
from xml.etree import ElementTree

from PIL import Image

from cloneone.core.contracts import MoleculeType, SequenceDocument, SourceProvenance
from cloneone.legacy.visualization import (
    _raster_label_font_px,
    _raster_title_font_px,
    plasmid_raster,
    plasmid_svg,
)
from cloneone.services.plasmid_mapping import map_png, map_svg, restriction_overlay_features
from cloneone.services.restriction_mapping import restriction_map_svg


def _feature_rows(count: int, length: int) -> list[dict]:
    width = max(30, length // (count * 2))
    spacing = length / count
    return [
        {
            "type": "CDS" if index % 2 == 0 else "promoter",
            "label": f"feature_{index:02d}",
            "start": int(index * spacing),
            "end": min(length, int(index * spacing) + width),
            "strand": 1 if index % 3 else -1,
        }
        for index in range(count)
    ]


def _site_rows(count: int, length: int) -> list[dict]:
    return [
        {
            "enzyme": f"Enz{index:02d}",
            "recognition_site": "GGTACC",
            "recognition_start_0b": int(index * length / count),
            "cut_boundary_0b": int(index * length / count),
            "cut_boundary": int(index * length / count) + 1,
            "end_type": "blunt" if index % 2 == 0 else "5_prime_overhang",
        }
        for index in range(count)
    ]


def test_circular_visualization_renders_all_features_and_sites_without_mcs_dependency():
    length = 12_000
    features = _feature_rows(24, length)
    sites = _site_rows(40, length)
    svg = plasmid_svg(
        length,
        features=features + restriction_overlay_features(sites),
        title="uncapped fixture",
    )

    assert 'data-feature-count="24"' in svg
    assert 'data-restriction-site-count="40"' in svg
    assert svg.count('data-kind="restriction-site-tick"') == 40
    assert "uncapped fixture" in svg
    ElementTree.fromstring(svg)
    for feature in features:
        assert feature["label"] in svg
    for site in sites:
        assert site["enzyme"] in svg


def test_restriction_svg_has_no_previous_36_or_60_label_ceiling():
    sites = _site_rows(75, 15_000)
    circular = restriction_map_svg(
        15_000,
        sites,
        topology="circular",
        title="circular sites",
    )
    linear = restriction_map_svg(
        15_000,
        sites,
        topology="linear",
        title="linear sites",
    )

    assert 'data-site-count="75"' in circular
    assert 'data-site-count="75"' in linear
    assert circular.count('data-kind="restriction-site-label"') == 75
    assert linear.count('data-kind="restriction-site-label"') == 75
    ElementTree.fromstring(circular)
    ElementTree.fromstring(linear)
    for site in sites:
        assert site["enzyme"] in circular
        assert site["enzyme"] in linear


def test_plasmid_mapper_uses_the_canonical_cloneone_visualization_path():
    length = 4_000
    document = SequenceDocument(
        name="shared renderer",
        sequence="ATGC" * 1_000,
        molecule_type=MoleculeType.DNA,
        topology="circular",
        source=SourceProvenance(method="test"),
    )
    features = _feature_rows(8, length)
    svg = map_svg(document, features, topology="circular", title=document.name)
    canonical_svg = plasmid_svg(
        length,
        features=features,
        title=document.name,
        size=620,
        width=760,
        height=620,
    )

    assert svg == canonical_svg
    assert 'aria-label="Circular plasmid map"' in svg
    assert 'data-feature-count="8"' in svg
    assert "#FCFDFA" in svg
    assert "shared renderer" in svg


def test_raster_export_uses_larger_readable_fonts_for_tiff_and_png():
    assert _raster_label_font_px(12, scale=3.0) >= 36
    assert _raster_label_font_px(13, scale=3.0) >= 39
    assert _raster_title_font_px(14, scale=3.0) >= 48


def test_uncapped_plasmid_raster_preserves_requested_dpi():
    length = 10_000
    png = plasmid_raster(
        length,
        features=_feature_rows(18, length),
        restriction_sites=_site_rows(30, length),
        title="dense raster",
        dpi=600,
    )
    with Image.open(BytesIO(png)) as image:
        assert image.format == "PNG"
        assert image.info["dpi"][0] >= 599
        assert image.width >= 520 * 6
        assert image.height >= 520 * 6


def test_dense_linear_plasmid_export_expands_label_lanes():
    length = 12_000
    document = SequenceDocument(
        name="dense linear",
        sequence="ATGC" * 3_000,
        molecule_type=MoleculeType.DNA,
        topology="linear",
        source=SourceProvenance(method="test"),
    )
    png = map_png(
        document,
        _feature_rows(120, length),
        topology="linear",
        title=document.name,
        dpi=300,
    )
    with Image.open(BytesIO(png)) as image:
        assert image.info["dpi"][0] >= 299
        assert image.width == 1100 * 3
        assert image.height > 300 * 3


def test_the_raster_map_never_draws_a_missing_glyph_box():
    """Pillow's bundled font has no arrow: a label that wants one is rewritten.

    A strand arrow in an external feature label came out as a crossed box on
    the final construct map, which read as a missing locus number.
    """

    from PIL import ImageDraw, ImageFont

    from cloneone.legacy.visualization import _font_draws, _raster_text

    assert _raster_text("→ T7 promoter") == "> T7 promoter"
    assert _raster_text("← lacI") == "< lacI"
    # The substitutions are only for what the font cannot draw.
    assert _raster_text("5'-AmpR (2,350 bp)") == "5'-AmpR (2,350 bp)"

    font = ImageFont.load_default(size=40)
    assert not _font_draws(font, "→")
    assert _font_draws(font, "A")

    # Nothing the renderer draws is a box: compare every glyph against one no
    # Latin font carries.
    def pixels(text):
        probe = Image.new("L", (96, 96), 0)
        ImageDraw.Draw(probe).text((48, 48), text, font=font, fill=255, anchor="mm")
        return probe.tobytes()

    tofu = pixels("一")
    drawn = _raster_text("→ T7 promoter β 25 °C", font)
    assert all(pixels(char) != tofu for char in drawn if not char.isspace())
