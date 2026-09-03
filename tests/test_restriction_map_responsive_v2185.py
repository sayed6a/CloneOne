from io import BytesIO
from pathlib import Path

from PIL import Image, ImageDraw
from streamlit.testing.v1 import AppTest

from cloneone.services.restriction_mapping import (
    restriction_map_display_settings,
    restriction_map_png,
)
from cloneone.ui.showcase import _stable_key

ROOT = Path(__file__).resolve().parents[1]


def _site(boundary: int, *, enzyme: str = "EcoRI") -> dict:
    return {
        "enzyme": enzyme,
        "cut_boundary_0b": boundary,
        "cut_boundary": f"after base {boundary}",
        "end_type": "5' overhang",
    }


def test_restriction_map_ticks_scale_with_length_without_unbounded_font_changes():
    short_sites = [_site(500), _site(1500, enzyme="BamHI")]
    long_sites = [_site(500_000), _site(1_500_000, enzyme="BamHI")]

    short = restriction_map_display_settings(2_000, short_sites, title="Example plasmid")
    long = restriction_map_display_settings(2_000_000, long_sites, title="Example plasmid")

    assert short["tick_values"] == (0, 500, 1_000, 1_500, 2_000)
    assert long["tick_values"][0] == 0
    assert long["tick_values"][-1] == 2_000_000
    assert 4 <= len(long["tick_values"]) <= 8
    assert short["label_font_px"] == long["label_font_px"]
    assert 18 <= int(short["label_font_px"]) <= 26
    assert 24 <= int(short["title_font_px"]) <= 38


def test_restriction_map_uses_bounded_density_aware_labels_and_draws_map_name(monkeypatch):
    sparse = [_site(100)]
    dense = [_site(index * 25, enzyme=f"Enzyme{index}") for index in range(120)]
    sparse_style = restriction_map_display_settings(4_000, sparse, title="pSparse")
    dense_style = restriction_map_display_settings(4_000, dense, title="pDense")

    assert int(dense_style["label_font_px"]) < int(sparse_style["label_font_px"])
    assert int(dense_style["label_font_px"]) >= 18
    assert int(dense_style["lane_gap_px"]) >= int(dense_style["label_font_px"]) + 14

    rendered_text: list[str] = []
    original_text = ImageDraw.ImageDraw.text

    def record_text(draw, position, text, *args, **kwargs):
        rendered_text.append(str(text))
        return original_text(draw, position, text, *args, **kwargs)

    monkeypatch.setattr(ImageDraw.ImageDraw, "text", record_text)
    restriction_map_png(
        4_000,
        sparse,
        topology="linear",
        title="My named plasmid map",
        dpi=600,
    )

    assert "My named plasmid map" in rendered_text


def test_dense_circular_map_expands_vertically_to_keep_label_spacing():
    dense = [_site(index * 25, enzyme=f"Enzyme{index}") for index in range(120)]

    payload = restriction_map_png(
        4_000,
        dense,
        topology="circular",
        title="Dense circular map",
        dpi=600,
    )

    with Image.open(BytesIO(payload)) as image:
        assert image.width == 2_200
        assert image.height > 2_200


def test_circular_scale_omits_a_terminal_tick_that_would_overlap_the_origin(monkeypatch):
    rendered_text: list[str] = []
    original_text = ImageDraw.ImageDraw.text

    def record_text(draw, position, text, *args, **kwargs):
        rendered_text.append(str(text))
        return original_text(draw, position, text, *args, **kwargs)

    monkeypatch.setattr(ImageDraw.ImageDraw, "text", record_text)
    restriction_map_png(
        8_200,
        [],
        topology="circular",
        title="Circular scale",
        dpi=600,
    )

    assert "0 / 8,200 bp" in rendered_text
    assert "8,000 bp" not in rendered_text


def test_restriction_mapper_name_defaults_from_input_and_can_be_edited():
    app = AppTest.from_file(str(ROOT / "cloneone" / "ui" / "application.py")).run(timeout=30)
    app.button(key="showcase_top_tools_v2137").click().run(timeout=30)
    app.button(
        key=f"showcase_basic_{_stable_key('Find Restriction Sites & Map')}_v2160"
    ).click().run(timeout=30)
    app.text_input(key="restriction_mapper_v2141_paste_name").set_value("pResponsive")
    app.text_area(key="restriction_mapper_v2141_paste_text").set_value(
        "AAAAGAATTCAAAAGGATCCAAAA"
    )
    app.button(key="restriction_mapper_v2141_load_paste").click().run(timeout=30)

    assert not app.exception
    assert app.text_input(key="restriction_mapper_map_name_v2185").value == "pResponsive"

    app.text_input(key="restriction_mapper_map_name_v2185").set_value(
        "My responsive restriction map"
    )
    app.button(key="run_restriction_mapper_v2141").click().run(timeout=30)

    assert not app.exception
    assert (
        app.session_state["restriction_mapper_map_name_v2185"]
        == "My responsive restriction map"
    )
