from __future__ import annotations

import html
import io
import math
import re

from cloneone.legacy.construct_review_tools import feature_label

COLORS = {
    "backbone": "#26363D",
    "insert": "#5F8192",
    "restriction": "#69767C",
    "junction": "#8A7196",
    "feature": "#64896B",
    "variant": "#B38E46",
}
FEATURE_COLORS = {
    "insert": "#5F8192",
    "cds": "#5F8192",
    "gene": "#5F8192",
    "origin": "#B38E46",
    "promoter": "#8A7196",
    "terminator": "#8A7196",
    "mcs": "#69767C",
    "tag": "#8A7196",
    "resistance": "#64896B",
    "restriction": "#69767C",
    "other": "#69767C",
}

_CDS_TONES = ("#5F8192", "#497187", "#7897A7")
_HEX_COLOUR = re.compile(r"#[0-9A-Fa-f]{6}")


def _feature_category(feature):
    explicit = str(feature.get("category") or "").strip().casefold()
    typ = str(feature.get("type", "")).casefold()
    label = feature_label(feature).casefold()
    token = f"{explicit} {typ} {label}"
    if explicit in {"restriction", "restriction site", "restriction_site"} or typ == "restriction_site":
        return "restriction"
    if label == "insert" or "desired gene" in label:
        return "insert"
    if "multiple cloning" in label or label == "mcs" or " mcs" in label:
        return "mcs"
    if "ori" in label or "origin" in typ or "rep_origin" in typ:
        return "origin"
    if "promoter" in typ or "promoter" in label:
        return "promoter"
    if "terminator" in typ or "terminator" in label:
        return "terminator"
    if "tag" in label or "his6" in label or "flag" in label:
        return "tag"
    if any(value in token for value in ("resistance", "selectable", "marker", "antibiotic")):
        return "resistance"
    if any(value in label for value in ("kan", "amp", "bla", "neo", "chlor", "tet", "cat")):
        return "resistance"
    if typ in {"cds", "gene"}:
        return typ
    return "other"


def _feature_parts(feature, length):
    parts = feature.get("parts") or [
        {
            "start": feature.get("start", 0),
            "end": feature.get("end", 0),
            "strand": feature.get("strand", 1),
        }
    ]
    out = []
    for part in parts:
        start = max(0, min(length, int(part.get("start", 0) or 0)))
        end = max(0, min(length, int(part.get("end", 0) or 0)))
        strand = int(part.get("strand", feature.get("strand", 0)) or 0)
        if end > start:
            out.append((start, end, strand))
    return out


def _feature_color(feature):
    explicit = str(feature.get("color") or "")
    if _HEX_COLOUR.fullmatch(explicit):
        return explicit.upper()
    return FEATURE_COLORS.get(_feature_category(feature), FEATURE_COLORS["other"])


def _display_strand(feature, parts):
    strand = int(feature.get("strand", 0) or 0)
    if strand in (-1, 1):
        return strand
    part_strands = {part[2] for part in parts if part[2] in (-1, 1)}
    return next(iter(part_strands)) if len(part_strands) == 1 else 0


def _site_value(site, key):
    value = site.get(key)
    if isinstance(value, (list, tuple)):
        value = value[0] if value else None
    return value


def _site_from_mapping(site, length, *, feature_site=False):
    if not isinstance(site, dict):
        return None
    qualifiers = site.get("qualifiers") or {}
    name = (
        _site_value(site, "enzyme")
        or _site_value(site, "name")
        or _site_value(qualifiers, "enzyme")
        or _site_value(site, "label")
        or "site"
    )
    position_key = None
    for key in ("cut_boundary_0b", "position_0b", "recognition_start_0b", "position", "start"):
        if _site_value(site, key) not in (None, ""):
            position_key = key
            break
    if position_key is None:
        return None
    try:
        position_value = int(_site_value(site, position_key))
    except (TypeError, ValueError):
        return None
    if position_key == "position" and not feature_site:
        position_0b = max(0, position_value - 1)
    else:
        position_0b = position_value
    position_0b %= max(1, length)
    display_value = _site_value(site, "cut_boundary")
    if display_value in (None, ""):
        display_value = position_value if position_key == "position" else position_0b + 1
    try:
        display = f"{int(display_value):,}"
    except (TypeError, ValueError):
        display = str(display_value)
    clean_name = str(name).strip() or "site"
    if feature_site:
        clean_name = re.sub(r"\s*\([^)]*\)\s*$", "", clean_name).strip() or "site"
    colour = str(site.get("color") or COLORS["restriction"])
    if not _HEX_COLOUR.fullmatch(colour):
        colour = COLORS["restriction"]
    return {
        "name": clean_name,
        "position_0b": position_0b,
        "display_position": display,
        "label": f"{clean_name} · {display}",
        "color": colour.upper(),
    }


def _restriction_sites(features, explicit_sites, length):
    raw_sites = list(explicit_sites or [])
    for feature in features:
        if _feature_category(feature) == "restriction":
            site = _site_from_mapping(feature, length, feature_site=True)
            if site:
                raw_sites.append(site)
        for key in ("restriction_sites", "sites"):
            nested = feature.get(key) or []
            if isinstance(nested, dict):
                nested = [nested]
            raw_sites.extend(nested)

    output = []
    seen = set()
    for raw in raw_sites:
        if isinstance(raw, dict) and {"position_0b", "display_position", "label"} <= set(raw):
            site = dict(raw)
        else:
            site = _site_from_mapping(raw, length)
        if not site:
            continue
        identity = (str(site["name"]).casefold(), int(site["position_0b"]))
        if identity in seen:
            continue
        seen.add(identity)
        output.append(site)
    return sorted(output, key=lambda item: (item["position_0b"], item["name"].casefold()))


def _drawable_features(features, length):
    output = []
    for feature in features:
        parts = _feature_parts(feature, length)
        if not parts or _feature_category(feature) == "restriction":
            continue
        # Whole-record source annotations remain available in metadata but do
        # not cover the useful feature ring.
        if str(feature.get("type") or "").casefold() == "source":
            continue
        output.append((feature, parts))
    return sorted(output, key=lambda item: -sum(end - start for start, end, _ in item[1]))


def _angle_radians(position, length):
    return (2 * math.pi * (position / max(1, length))) - (math.pi / 2)


def _point(cx, cy, position, length, radius):
    angle = _angle_radians(position, length)
    return cx + radius * math.cos(angle), cy + radius * math.sin(angle)


def _place_external_labels(items, *, width, height, cx, cy, radius):
    top = 28.0
    bottom = height - 28.0
    for item in items:
        angle = _angle_radians(item["position"], item["length"])
        item["angle"] = angle
        item["side"] = "right" if math.cos(angle) >= 0 else "left"
        item["desired_y"] = cy + (radius + 48) * math.sin(angle)
    for side in ("left", "right"):
        group = sorted(
            (item for item in items if item["side"] == side),
            key=lambda item: item["desired_y"],
        )
        if not group:
            continue
        gap = min(18.0, (bottom - top) / max(1, len(group) - 1))
        positions = []
        for item in group:
            label_y = max(top, min(bottom, item["desired_y"]))
            if positions:
                label_y = max(label_y, positions[-1] + gap)
            positions.append(label_y)
        if positions[-1] > bottom:
            shift = positions[-1] - bottom
            positions = [position - shift for position in positions]
        for index in range(len(positions) - 2, -1, -1):
            positions[index] = min(positions[index], positions[index + 1] - gap)
        if positions[0] < top:
            shift = top - positions[0]
            positions = [position + shift for position in positions]
        for item, label_y in zip(group, positions, strict=True):
            item["label_y"] = label_y
            item["label_x"] = cx + radius + 55 if side == "right" else cx - radius - 55
            item["elbow_x"] = cx + radius + 38 if side == "right" else cx - radius - 38
    return items


def _plasmid_layout(
    length,
    features,
    *,
    insert_start=None,
    insert_end=None,
    restriction_sites=None,
    width=520,
    height=520,
):
    length = max(1, int(length))
    width = max(360, int(width))
    height = max(360, int(height))
    all_features = list(features or [])
    if (
        insert_start is not None
        and insert_end is not None
        and not any(_feature_category(feature) == "insert" for feature in all_features)
    ):
        all_features.append(
            {
                "type": "misc_feature",
                "start": insert_start,
                "end": insert_end,
                "strand": 1,
                "label": "insert",
            }
        )
    drawable = _drawable_features(all_features, length)
    sites = _restriction_sites(all_features, restriction_sites, length)
    base_span = min(width, height)
    radius = base_span * 0.31
    feature_width = max(16.0, base_span * 0.042)
    category_counts = {}
    feature_entries = []
    external = []
    for feature, parts in drawable:
        category = _feature_category(feature)
        category_counts[category] = category_counts.get(category, 0) + 1
        explicit_colour = str(feature.get("color") or "")
        colour = _feature_color(feature)
        if category in {"cds", "gene"} and not _HEX_COLOUR.fullmatch(explicit_colour):
            colour = _CDS_TONES[(category_counts[category] - 1) % len(_CDS_TONES)]
        label = feature_label(feature).strip() or str(feature.get("type") or "feature")
        strand = _display_strand(feature, parts)
        longest = max(parts, key=lambda part: part[1] - part[0])
        midpoint = (longest[0] + longest[1]) / 2
        arc_length = 2 * math.pi * radius * (longest[1] - longest[0]) / length
        text_width = len(label) * 8.6
        radial_excess = math.hypot(radius, text_width / 2) - radius
        inline = (
            arc_length >= max(42.0, text_width + feature_width * 2)
            and radial_excess + 7 <= feature_width / 2 - 2
            and text_width <= radius * 0.80
        )
        entry = {
            "feature": feature,
            "parts": parts,
            "category": category,
            "color": colour,
            "label": label,
            "strand": strand,
            "label_part": longest,
            "midpoint": midpoint,
            "arc_length": arc_length,
            "inline": inline,
        }
        feature_entries.append(entry)
        if not inline:
            direction = "→ " if strand > 0 else ("← " if strand < 0 else "")
            external.append(
                {
                    "kind": "feature",
                    "label": direction + label,
                    "position": midpoint,
                    "length": length,
                    "color": colour,
                }
            )
    for site in sites:
        external.append(
            {
                "kind": "restriction-site",
                "label": site["label"],
                "position": site["position_0b"],
                "length": length,
                "color": site["color"],
            }
        )

    side_counts = {"left": 0, "right": 0}
    for item in external:
        angle = _angle_radians(item["position"], length)
        side_counts["right" if math.cos(angle) >= 0 else "left"] += 1
    max_side = max(side_counts.values(), default=0)
    longest_label = max((len(item["label"]) for item in external), default=0)
    label_room = longest_label * 6.2
    width = max(width, int(2 * (radius + 82 + label_room)))
    height = max(height, int(72 + max_side * 18))
    cx, cy = width / 2, height / 2
    external = _place_external_labels(
        external,
        width=width,
        height=height,
        cx=cx,
        cy=cy,
        radius=radius,
    )
    return {
        "length": length,
        "width": width,
        "height": height,
        "cx": cx,
        "cy": cy,
        "radius": radius,
        "feature_width": feature_width,
        "features": feature_entries,
        "sites": sites,
        "external": external,
    }


def _arc_path(cx, cy, start, end, radius, length):
    span = max(0, end - start)
    if span >= length:
        top_x, top_y = _point(cx, cy, 0, length, radius)
        bottom_x, bottom_y = _point(cx, cy, length / 2, length, radius)
        return (
            f"M{top_x:.2f},{top_y:.2f} "
            f"A{radius:.2f},{radius:.2f} 0 1 1 {bottom_x:.2f},{bottom_y:.2f} "
            f"A{radius:.2f},{radius:.2f} 0 1 1 {top_x:.2f},{top_y:.2f}"
        )
    x1, y1 = _point(cx, cy, start, length, radius)
    x2, y2 = _point(cx, cy, end, length, radius)
    large = 1 if span / length > 0.5 else 0
    return f"M{x1:.2f},{y1:.2f} A{radius:.2f},{radius:.2f} 0 {large} 1 {x2:.2f},{y2:.2f}"


def _arrow_points(cx, cy, position, length, radius, strand, feature_width):
    angle = _angle_radians(position, length)
    tangent_x, tangent_y = -math.sin(angle), math.cos(angle)
    if strand < 0:
        tangent_x, tangent_y = -tangent_x, -tangent_y
    normal_x, normal_y = -tangent_y, tangent_x
    point_x, point_y = _point(cx, cy, position, length, radius)
    tip = (
        point_x + tangent_x * feature_width * 1.02,
        point_y + tangent_y * feature_width * 1.02,
    )
    base = (
        point_x - tangent_x * feature_width * 0.42,
        point_y - tangent_y * feature_width * 0.42,
    )
    half_height = feature_width * 0.52
    return (
        tip,
        (base[0] + normal_x * half_height, base[1] + normal_y * half_height),
        (base[0] - normal_x * half_height, base[1] - normal_y * half_height),
    )


def plasmid_svg(
    length,
    insert_start=None,
    insert_end=None,
    features=None,
    size=520,
    title="pCOne",
    *,
    restriction_sites=None,
    width=None,
    height=None,
):
    """Render the scalable CloneOne circular-map structure without item caps.

    Every supplied feature is considered. Restriction-site leaders originate at
    their actual coordinates and use as many collision-aware label lanes as the
    input requires. Biological interpretation remains outside this renderer.
    """
    if int(length or 0) <= 0:
        return "<div>No sequence</div>"
    layout = _plasmid_layout(
        length,
        features,
        insert_start=insert_start,
        insert_end=insert_end,
        restriction_sites=restriction_sites,
        width=width or size,
        height=height or size,
    )
    cx = layout["cx"]
    cy = layout["cy"]
    radius = layout["radius"]
    feature_width = layout["feature_width"]
    sequence_length = layout["length"]
    output = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {layout["width"]} '
            f'{layout["height"]}" width="100%" role="img" aria-label="Circular plasmid map" '
            f'data-feature-count="{len(layout["features"])}" '
            f'data-restriction-site-count="{len(layout["sites"])}">'
        ),
        "<title>CloneOne circular plasmid map</title>",
        (
            "<desc>Annotation-driven, read-only sequence geometry with directional feature tags "
            "and restriction-site leaders at their calculated coordinates.</desc>"
        ),
        '<rect width="100%" height="100%" fill="#FCFDFA"/>',
        (
            f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{radius:.2f}" fill="none" '
            f'stroke="{COLORS["backbone"]}" stroke-width="3.5"/>'
        ),
    ]

    for entry in layout["features"]:
        safe_label = html.escape(entry["label"])
        for start, end, part_strand in entry["parts"]:
            effective_strand = part_strand or entry["strand"]
            gap_bp = sequence_length * (feature_width * 0.60) / (2 * math.pi * radius)
            rendered_start = start + gap_bp
            rendered_end = end - gap_bp
            if rendered_end <= rendered_start:
                rendered_start, rendered_end = start, end
            path = _arc_path(cx, cy, rendered_start, rendered_end, radius, sequence_length)
            output.append(
                f'<path d="{path}" fill="none" stroke="{entry["color"]}" '
                f'stroke-width="{feature_width:.1f}" stroke-linecap="round" '
                f'data-kind="feature" data-label="{html.escape(entry["label"], quote=True)}">'
                f"<title>{safe_label}: {start + 1:,}–{end:,} bp</title></path>"
            )
            if effective_strand and entry["category"] != "mcs":
                arrow_position = rendered_end if effective_strand > 0 else rendered_start
                points = _arrow_points(
                    cx,
                    cy,
                    arrow_position,
                    sequence_length,
                    radius,
                    effective_strand,
                    feature_width,
                )
                point_text = " ".join(f"{x:.1f},{y:.1f}" for x, y in points)
                output.append(
                    f'<polygon points="{point_text}" fill="{entry["color"]}" '
                    f'data-kind="feature-arrow"><title>{safe_label}</title></polygon>'
                )
        if entry["inline"]:
            midpoint = entry["midpoint"]
            label_x, label_y = _point(cx, cy, midpoint, sequence_length, radius)
            rotation = math.degrees(2 * math.pi * midpoint / sequence_length)
            if 90 < rotation < 270:
                rotation += 180
            font_size = max(
                7.0,
                min(13.0, entry["arc_length"] / max(6.0, len(entry["label"]) * 0.62)),
            )
            output.append(
                f'<text x="{label_x:.1f}" y="{label_y:.1f}" '
                f'transform="rotate({rotation:.1f} {label_x:.1f} {label_y:.1f})" '
                f'text-anchor="middle" dominant-baseline="middle" font-family="Arial,sans-serif" '
                f'font-weight="600" font-size="{font_size:.1f}" fill="#FFFFFF" '
                f'data-kind="feature-label">{safe_label}</text>'
            )

    for item in layout["external"]:
        source_radius = radius + feature_width / 2 + (10 if item["kind"] == "restriction-site" else 5)
        source_x, source_y = _point(
            cx,
            cy,
            item["position"],
            sequence_length,
            source_radius,
        )
        if item["kind"] == "restriction-site":
            tick_x, tick_y = _point(
                cx,
                cy,
                item["position"],
                sequence_length,
                radius - feature_width / 2 - 3,
            )
            output.append(
                f'<line x1="{tick_x:.1f}" y1="{tick_y:.1f}" x2="{source_x:.1f}" '
                f'y2="{source_y:.1f}" stroke="{item["color"]}" stroke-width="1.7" '
                f'data-kind="restriction-site-tick"/>'
            )
        side = item["side"]
        line_end = item["label_x"] - 4 if side == "right" else item["label_x"] + 4
        anchor = "start" if side == "right" else "end"
        safe_label = html.escape(item["label"])
        output.append(
            f'<polyline points="{source_x:.1f},{source_y:.1f} '
            f'{item["elbow_x"]:.1f},{item["label_y"]:.1f} '
            f'{line_end:.1f},{item["label_y"]:.1f}" fill="none" '
            f'stroke="{item["color"]}" stroke-width="1.2" stroke-linecap="round" '
            f'data-kind="{item["kind"]}-leader"/>'
        )
        output.append(
            f'<text x="{item["label_x"]:.1f}" y="{item["label_y"]:.1f}" '
            f'text-anchor="{anchor}" dominant-baseline="middle" font-size="13" '
            f'font-family="Arial,sans-serif" fill="#38464B" '
            f'data-kind="{item["kind"]}-label">{safe_label}</text>'
        )

    centre_radius = radius * 0.48
    output.append(
        f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{centre_radius:.1f}" fill="#FCFDFA"/>'
    )
    safe_title = html.escape(str(title or "pCOne"))
    title_font = max(14.0, min(26.0, radius * 2.1 / max(1.0, len(str(title or "pCOne")) * 0.58)))
    output.append(
        f'<text x="{cx:.1f}" y="{cy - 7:.1f}" text-anchor="middle" '
        f'font-size="{title_font:.1f}" font-family="Arial,sans-serif" font-weight="700" '
        f'fill="#203038">{safe_title}</text>'
    )
    output.append(
        f'<text x="{cx:.1f}" y="{cy + 22:.1f}" text-anchor="middle" '
        f'font-size="{max(14.0, min(20.0, radius * 0.11)):.1f}" font-family="Arial,sans-serif" '
        f'fill="#52636A">{sequence_length:,} bp</text>'
    )
    output.append("</svg>")
    return "".join(output)


def _raster_label_font_px(base_size, *, scale):
    return max(36, int(round(base_size * scale)))


def _raster_title_font_px(base_size, *, scale):
    return max(48, int(round(base_size * scale)))


# Pillow draws with its own bundled font, which carries Latin text and little
# else: an arrow, a prime, a times sign or a Greek letter comes out as a
# crossed box. Every raster label goes through _raster_text first, which
# writes the common scientific marks in letters the font does have and drops
# anything it still cannot draw, so a map never shows a box.
_RASTER_GLYPHS = {
    "\u2192": ">",
    "\u2190": "<",
    "\u2191": "^",
    "\u2193": "v",
    "\u2032": "'",
    "\u2033": '"',
    "\u2013": "-",
    "\u2014": "-",
    "\u2022": "-",
    "\u00d7": "x",
    "\u2265": ">=",
    "\u2264": "<=",
    "\u03bc": "u",
    "\u00b5": "u",
    "\u0394": "delta ",
    "\u03b1": "alpha",
    "\u03b2": "beta",
    "\u03b3": "gamma",
    "\u03bb": "lambda",
    "\u00a0": " ",
    "\u2009": " ",
    "\u202f": " ",
}
# A character no Latin font carries: what the font's "missing glyph" box
# looks like, which is how a glyph it does have is told apart from one it
# does not.
_TOFU = "\u4e00"
_GLYPH_CACHE: dict = {}


def _glyph_pixels(font, char):
    from PIL import Image, ImageDraw

    size = max(16, int(getattr(font, "size", 16) or 16) * 2)
    probe = Image.new("L", (size, size), 0)
    ImageDraw.Draw(probe).text((size / 2, size / 2), char, font=font, fill=255, anchor="mm")
    return probe.tobytes()


def _font_draws(font, char) -> bool:
    key = (str(getattr(font, "path", "")), int(getattr(font, "size", 0) or 0))
    known = _GLYPH_CACHE.get(key)
    if known is None:
        known = (_glyph_pixels(font, _TOFU), {})
        _GLYPH_CACHE[key] = known
    tofu, seen = known
    if char not in seen:
        seen[char] = _glyph_pixels(font, char) != tofu
    return seen[char]


def _raster_text(text, font=None):
    """A label the raster font can actually draw."""

    out = []
    for char in str(text or ""):
        replacement = _RASTER_GLYPHS.get(char)
        if replacement is not None:
            out.append(replacement)
        elif char in "\n\t" or char < "\u0080":
            out.append(char)
        elif font is None or _font_draws(font, char):
            out.append(char)
    return "".join(out)


def _load_font(size):
    from PIL import ImageFont

    return ImageFont.load_default(size=max(1, int(size)))


def _rotated_text(image, position, text, *, angle, font, fill):
    from PIL import Image, ImageDraw

    text = _raster_text(text, font)
    probe = ImageDraw.Draw(Image.new("RGBA", (1, 1)))
    box = probe.textbbox((0, 0), text, font=font)
    width = max(1, box[2] - box[0] + 12)
    height = max(1, box[3] - box[1] + 12)
    layer = Image.new("RGBA", (width, height), (0, 0, 0, 0))
    draw = ImageDraw.Draw(layer)
    draw.text((width / 2, height / 2), text, font=font, fill=fill, anchor="mm")
    rotated = layer.rotate(-angle, expand=True, resample=Image.Resampling.BICUBIC)
    image.alpha_composite(
        rotated,
        (
            int(position[0] - rotated.width / 2),
            int(position[1] - rotated.height / 2),
        ),
    )


def _centered_stroke_box(cx, cy, radius, stroke_width):
    """Return a Pillow ellipse box whose inward stroke is centred on radius.

    ``ImageDraw.arc`` and ``ImageDraw.ellipse`` place a thick outline inside
    their bounding ellipse. Expanding the ellipse by half the stroke width
    makes its visible centreline coincide with the plasmid backbone radius,
    matching SVG stroke geometry and the arrow/label projection.
    """
    outer_radius = radius + stroke_width / 2
    return (
        cx - outer_radius,
        cy - outer_radius,
        cx + outer_radius,
        cy + outer_radius,
    )


def plasmid_raster(
    length,
    features=None,
    title="pCOne",
    *,
    restriction_sites=None,
    width=760,
    height=620,
    dpi=300,
    fmt="PNG",
):
    """Render the same uncapped circular-map structure as a raster export."""
    from PIL import Image, ImageDraw

    if int(length or 0) <= 0:
        raise ValueError("Sequence length must be greater than zero.")
    layout = _plasmid_layout(
        length,
        features,
        restriction_sites=restriction_sites,
        width=width,
        height=height,
    )
    output_dpi = 600 if int(dpi) >= 600 else 300
    scale = output_dpi / 100.0
    image = Image.new(
        "RGBA",
        (int(layout["width"] * scale), int(layout["height"] * scale)),
        "#FCFDFA",
    )
    draw = ImageDraw.Draw(image)
    cx = layout["cx"] * scale
    cy = layout["cy"] * scale
    radius = layout["radius"] * scale
    feature_width = layout["feature_width"] * scale
    sequence_length = layout["length"]
    draw.ellipse(
        (cx - radius, cy - radius, cx + radius, cy + radius),
        outline=COLORS["backbone"],
        width=max(2, int(3.5 * scale)),
    )
    inline_font = _load_font(_raster_label_font_px(12.0, scale=scale))
    external_font = _load_font(_raster_label_font_px(13.0, scale=scale))
    for entry in layout["features"]:
        stroke_width = max(3, int(feature_width))
        feature_box = _centered_stroke_box(cx, cy, radius, stroke_width)
        for start, end, part_strand in entry["parts"]:
            effective_strand = part_strand or entry["strand"]
            gap_bp = sequence_length * (layout["feature_width"] * 0.60) / (
                2 * math.pi * layout["radius"]
            )
            rendered_start = start + gap_bp
            rendered_end = end - gap_bp
            if rendered_end <= rendered_start:
                rendered_start, rendered_end = start, end
            start_angle = math.degrees(_angle_radians(rendered_start, sequence_length))
            end_angle = math.degrees(_angle_radians(rendered_end, sequence_length))
            if end - start >= sequence_length:
                draw.ellipse(
                    feature_box,
                    outline=entry["color"],
                    width=stroke_width,
                )
            else:
                if end_angle <= start_angle:
                    end_angle += 360
                draw.arc(
                    feature_box,
                    start=start_angle,
                    end=end_angle,
                    fill=entry["color"],
                    width=stroke_width,
                )
            if effective_strand and entry["category"] != "mcs":
                arrow_position = rendered_end if effective_strand > 0 else rendered_start
                points = _arrow_points(
                    cx,
                    cy,
                    arrow_position,
                    sequence_length,
                    radius,
                    effective_strand,
                    stroke_width,
                )
                draw.polygon(points, fill=entry["color"])
        if entry["inline"]:
            label_position = _point(
                cx,
                cy,
                entry["midpoint"],
                sequence_length,
                radius,
            )
            rotation = math.degrees(2 * math.pi * entry["midpoint"] / sequence_length)
            if 90 < rotation < 270:
                rotation += 180
            _rotated_text(
                image,
                label_position,
                entry["label"],
                angle=rotation,
                font=inline_font,
                fill="#FFFFFF",
            )

    draw = ImageDraw.Draw(image)
    for item in layout["external"]:
        source_radius = layout["radius"] + layout["feature_width"] / 2 + (
            10 if item["kind"] == "restriction-site" else 5
        )
        source_x, source_y = _point(
            layout["cx"],
            layout["cy"],
            item["position"],
            sequence_length,
            source_radius,
        )
        source = (source_x * scale, source_y * scale)
        if item["kind"] == "restriction-site":
            tick_x, tick_y = _point(
                layout["cx"],
                layout["cy"],
                item["position"],
                sequence_length,
                layout["radius"] - layout["feature_width"] / 2 - 3,
            )
            draw.line(
                ((tick_x * scale, tick_y * scale), source),
                fill=item["color"],
                width=max(1, int(1.7 * scale)),
            )
        elbow = (item["elbow_x"] * scale, item["label_y"] * scale)
        line_end_x = item["label_x"] - 4 if item["side"] == "right" else item["label_x"] + 4
        line_end = (line_end_x * scale, item["label_y"] * scale)
        draw.line((source, elbow, line_end), fill=item["color"], width=max(1, int(1.2 * scale)))
        anchor = "lm" if item["side"] == "right" else "rm"
        draw.text(
            (item["label_x"] * scale, item["label_y"] * scale),
            _raster_text(item["label"], external_font),
            fill="#38464B",
            font=external_font,
            anchor=anchor,
        )

    centre_radius = layout["radius"] * 0.48 * scale
    draw.ellipse(
        (cx - centre_radius, cy - centre_radius, cx + centre_radius, cy + centre_radius),
        fill="#FCFDFA",
    )
    title_text = str(title or "pCOne")
    title_size = max(
        14.0,
        min(26.0, layout["radius"] * 2.1 / max(1.0, len(title_text) * 0.58)),
    )
    title_font = _load_font(_raster_title_font_px(title_size, scale=scale))
    length_font = _load_font(_raster_label_font_px(16.0, scale=scale))
    # Keep long construct names inside the circle instead of crossing features.
    import textwrap
    title_lines = textwrap.wrap(
        title_text,
        width=max(12, int(layout["radius"] * 1.4 / (title_size * 0.62))),
        break_long_words=True,
    ) or [""]
    title_y = cy - 14 * scale
    draw.multiline_text(
        (cx, title_y),
        _raster_text("\n".join(title_lines), title_font),
        fill="#203038",
        font=title_font,
        anchor="mm",
        align="center",
        spacing=3 * scale,
    )
    draw.text(
        (cx, title_y + (len(title_lines) * title_size / 2 + 20) * scale),
        f"{sequence_length:,} bp",
        fill="#52636A",
        font=length_font,
        anchor="mm",
    )
    output = io.BytesIO()
    format_name = str(fmt or "PNG").upper()
    save_kwargs = {"dpi": (output_dpi, output_dpi)}
    if format_name in {"JPG", "JPEG"}:
        format_name = "JPEG"
        save_kwargs["quality"] = 95
        image = image.convert("RGB")
    elif format_name in {"TIF", "TIFF"}:
        format_name = "TIFF"
        save_kwargs["compression"] = "tiff_lzw"
        image = image.convert("RGB")
    image.save(output, format=format_name, **save_kwargs)
    return output.getvalue()


def plasmid_pdf(
    length,
    features=None,
    title="pCOne",
    *,
    restriction_sites=None,
    width=760,
    height=620,
    dpi=300,
):
    """Export the canonical CloneOne circular-map rendering as a PDF."""
    from PIL import Image
    from reportlab.lib.pagesizes import landscape, letter
    from reportlab.lib.utils import ImageReader
    from reportlab.pdfgen import canvas

    png = plasmid_raster(
        length,
        features=features,
        title=title,
        restriction_sites=restriction_sites,
        width=width,
        height=height,
        dpi=dpi,
        fmt="PNG",
    )
    with Image.open(io.BytesIO(png)) as map_image:
        image_width, image_height = map_image.size

    output = io.BytesIO()
    page_width, page_height = landscape(letter)
    pdf = canvas.Canvas(output, pagesize=(page_width, page_height))
    margin = 24
    scale = min(
        (page_width - 2 * margin) / image_width,
        (page_height - 2 * margin) / image_height,
    )
    draw_width = image_width * scale
    draw_height = image_height * scale
    pdf.drawImage(
        ImageReader(io.BytesIO(png)),
        (page_width - draw_width) / 2,
        (page_height - draw_height) / 2,
        width=draw_width,
        height=draw_height,
        preserveAspectRatio=True,
        mask="auto",
    )
    pdf.showPage()
    pdf.save()
    return output.getvalue()


def linear_map_svg(
    length,
    insert_start=None,
    insert_end=None,
    variant_positions=None,
    width=1000,
    height=190,
    features=None,
    viewport_start=None,
    viewport_end=None,
    title=None,
):
    """Render CloneOne's canonical whole-construct overview with collision-aware labels.

    Feature arrows stay close to the backbone, while labels are distributed over
    multiple lanes with short leader lines. This prevents dense plasmid maps from
    writing GOI/vector feature names on top of one another when switching from
    circular to linear view.
    """
    if length <= 0:
        return "<div>No sequence</div>"

    source_features = list(features or [])
    if (
        insert_start is not None
        and insert_end is not None
        and not any(_feature_category(feature) == "insert" for feature in source_features)
    ):
        source_features.append(
            {
                "type": "misc_feature",
                "start": insert_start,
                "end": insert_end,
                "strand": 1,
                "label": "insert",
            }
        )

    feature_entries = []
    site_entries = _restriction_sites(source_features, None, length)
    x0, x1 = 75, width - 75
    scale = (x1 - x0) / max(1, length)
    lane_rights = {"top": [], "bottom": []}

    for feature, parts in _drawable_features(source_features, length):
        strand = _display_strand(feature, parts)
        label = feature_label(feature).strip() or str(feature.get("type") or "feature")

        qualifiers = feature.get("qualifiers") or {}
        locus_tag = qualifiers.get("locus_tag") or feature.get("locus_tag")
        if isinstance(locus_tag, (list, tuple)):
            locus_tag = locus_tag[0] if locus_tag else None
        if locus_tag:
            locus_tag = str(locus_tag).strip()
        if locus_tag and locus_tag not in label:
            label = f"{label} ({locus_tag})"

        label_part = max(parts, key=lambda part: part[1] - part[0])
        midpoint = x0 + ((label_part[0] + label_part[1]) / 2) * scale
        estimated_width = max(38.0, len(label) * 7.8)
        side = "top" if strand >= 0 else "bottom"

        lane = 0
        while (
            lane < len(lane_rights[side])
            and midpoint - estimated_width / 2 <= lane_rights[side][lane] + 8
        ):
            lane += 1

        if lane == len(lane_rights[side]):
            lane_rights[side].append(midpoint + estimated_width / 2)
        else:
            lane_rights[side][lane] = midpoint + estimated_width / 2

        feature_entries.append(
            {
                "parts": parts,
                "strand": strand,
                "label": label,
                "color": _feature_color(feature),
                "midpoint": midpoint,
                "side": side,
                "lane": lane,
            }
        )

    for site in site_entries:
        midpoint = x0 + site["position_0b"] * scale
        estimated_width = max(38.0, len(site["label"]) * 7.8)
        side = "top"
        lane = 0

        while (
            lane < len(lane_rights[side])
            and midpoint - estimated_width / 2 <= lane_rights[side][lane] + 8
        ):
            lane += 1

        if lane == len(lane_rights[side]):
            lane_rights[side].append(midpoint + estimated_width / 2)
        else:
            lane_rights[side][lane] = midpoint + estimated_width / 2

        feature_entries.append(
            {
                "parts": [],
                "strand": 0,
                "label": site["label"],
                "color": site["color"],
                "midpoint": midpoint,
                "side": side,
                "lane": lane,
                "site": site,
            }
        )

    top_count = max(1, len(lane_rights["top"]))
    bottom_count = max(1, len(lane_rights["bottom"]))
    title_band = 38 if title else 0
    y = title_band + 52 + top_count * 20
    actual_height = max(height + title_band, int(y + 82 + bottom_count * 20))

    svg = [
        (
            f'<svg viewBox="0 0 {width} {actual_height}" width="100%" role="img" '
            f'aria-label="Linear construct browser overview" '
            f'data-feature-count="{len(feature_entries) - len(site_entries)}" '
            f'data-restriction-site-count="{len(site_entries)}">'
        )
    ]

    if title:
        svg.append(
            f'<text x="{width / 2:.1f}" y="24" text-anchor="middle" '
            f'font-size="18" font-family="Arial,sans-serif" font-weight="700" '
            f'fill="#203038">{html.escape(str(title))}</text>'
        )

    if viewport_start is not None and viewport_end is not None:
        viewport_x = x0 + max(0, viewport_start) * scale
        viewport_width = max(
            2,
            (min(length, viewport_end) - max(0, viewport_start)) * scale,
        )
        svg.append(
            f'<rect x="{viewport_x:.1f}" y="18" width="{viewport_width:.1f}" '
            f'height="{actual_height - 45}" rx="4" fill="#DCEBFF" opacity="0.75"/>'
        )

    svg.append(
        f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" '
        f'stroke="{COLORS["backbone"]}" stroke-width="3"/>'
    )

    for entry in feature_entries:
        if "site" in entry:
            site_x = entry["midpoint"]
            svg.append(
                f'<line x1="{site_x:.1f}" y1="{y - 12:.1f}" x2="{site_x:.1f}" '
                f'y2="{y + 12:.1f}" stroke="{entry["color"]}" stroke-width="2.5" '
                f'data-kind="restriction-site"/>'
            )
        else:
            for start, end, part_strand in entry["parts"]:
                strand = part_strand or entry["strand"]
                start_x = x0 + start * scale
                end_x = x0 + end * scale
                feature_y = y - 18 if strand >= 0 else y + 18
                arrow_height = 14

                if strand > 0:
                    tip = min(10, max(4, (end_x - start_x) * 0.25))
                    points = (
                        f"{start_x:.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{max(start_x, end_x - tip):.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{end_x:.1f},{feature_y:.1f} "
                        f"{max(start_x, end_x - tip):.1f},{feature_y + arrow_height / 2:.1f} "
                        f"{start_x:.1f},{feature_y + arrow_height / 2:.1f}"
                    )
                elif strand < 0:
                    tip = min(10, max(4, (end_x - start_x) * 0.25))
                    points = (
                        f"{end_x:.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{min(end_x, start_x + tip):.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{start_x:.1f},{feature_y:.1f} "
                        f"{min(end_x, start_x + tip):.1f},{feature_y + arrow_height / 2:.1f} "
                        f"{end_x:.1f},{feature_y + arrow_height / 2:.1f}"
                    )
                else:
                    points = (
                        f"{start_x:.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{end_x:.1f},{feature_y - arrow_height / 2:.1f} "
                        f"{end_x:.1f},{feature_y + arrow_height / 2:.1f} "
                        f"{start_x:.1f},{feature_y + arrow_height / 2:.1f}"
                    )

                svg.append(
                    f'<polygon points="{points}" fill="{entry["color"]}" opacity="0.95" '
                    f'data-kind="feature"><title>{html.escape(entry["label"])}</title></polygon>'
                )

        if entry["side"] == "top":
            label_y = (title_band + 24 if title else 18) + entry["lane"] * 18
            leader_end = label_y + 4
            leader_start = y - 27
        else:
            label_y = y + 58 + entry["lane"] * 18
            leader_end = label_y - 10
            leader_start = y + 27

        svg.append(
            f'<line x1="{entry["midpoint"]:.1f}" y1="{leader_start:.1f}" '
            f'x2="{entry["midpoint"]:.1f}" y2="{leader_end:.1f}" '
            f'stroke="#9AA3AD" stroke-width="0.8"/>'
        )
        svg.append(
            f'<text x="{entry["midpoint"]:.1f}" y="{label_y:g}" text-anchor="middle" '
            f'font-size="12" font-family="Arial,sans-serif" fill="#30343B">'
            f'{html.escape(entry["label"])}</text>'
        )

    for pos in variant_positions or []:
        variant_x = x0 + (pos - 1) * scale
        svg.append(
            f'<circle cx="{variant_x}" cy="{y}" r="4" fill="{COLORS["variant"]}"/>'
        )

    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + (x1 - x0) * fraction
        bp = 1 if fraction == 0 else round(length * fraction)
        svg.append(
            f'<line x1="{x:.1f}" y1="{y - 5}" x2="{x:.1f}" y2="{y + 5}" '
            f'stroke="#606872" stroke-width="1"/>'
        )
        svg.append(
            f'<text x="{x:.1f}" y="{actual_height - 4}" text-anchor="middle" '
            f'font-size="10" font-family="Arial,sans-serif" fill="#606872">{bp:,}</text>'
        )

    svg.append("</svg>")
    return "".join(svg)


def linear_map_raster(
    length,
    features=None,
    title="Sequence map",
    *,
    restriction_sites=None,
    width=1100,
    height=300,
    dpi=300,
    fmt="PNG",
):
    """Render the canonical linear layout as PNG or lossless TIFF."""
    from PIL import Image, ImageDraw

    if int(length or 0) <= 0:
        raise ValueError("Sequence length must be greater than zero.")
    length = int(length)
    width = max(640, int(width))
    height = max(240, int(height))
    source_features = list(features or [])
    drawable = _drawable_features(source_features, length)
    sites = _restriction_sites(source_features, restriction_sites, length)
    # Reserve real space for long labels at either sequence end.
    longest = max([len(feature_label(f)) for f, _ in drawable] + [len(s["label"]) for s in sites] + [0])
    margin = max(90.0, longest * 4.3 + 24)
    width = max(width, int(2 * margin + 640))
    x0, x1 = margin, width - margin
    bp_scale = (x1 - x0) / length
    lane_rights = {"top": [], "bottom": []}
    entries = []
    for feature, parts in drawable:
        strand = _display_strand(feature, parts)
        label = feature_label(feature).strip() or str(feature.get("type") or "feature")

        qualifiers = feature.get("qualifiers") or {}
        locus_tag = qualifiers.get("locus_tag") or feature.get("locus_tag")
        if isinstance(locus_tag, (list, tuple)):
            locus_tag = locus_tag[0] if locus_tag else None
        if locus_tag:
            locus_tag = str(locus_tag).strip()
        if locus_tag and locus_tag not in label:
            label = f"{label} ({locus_tag})"

        label_part = max(parts, key=lambda part: part[1] - part[0])
        midpoint = x0 + ((label_part[0] + label_part[1]) / 2) * bp_scale
        estimated_width = max(44.0, len(label) * 8.6)
        side = "top" if strand >= 0 else "bottom"

        lane = 0
        while (
            lane < len(lane_rights[side])
            and midpoint - estimated_width / 2 <= lane_rights[side][lane] + 12
        ):
            lane += 1

        if lane == len(lane_rights[side]):
            lane_rights[side].append(midpoint + estimated_width / 2)
        else:
            lane_rights[side][lane] = midpoint + estimated_width / 2

        entries.append(
            {
                "parts": parts,
                "strand": strand,
                "label": label,
                "color": _feature_color(feature),
                "midpoint": midpoint,
                "side": side,
                "lane": lane,
            }
        )

    for site in sites:
        midpoint = x0 + site["position_0b"] * bp_scale
        estimated_width = max(44.0, len(site["label"]) * 8.6)
        lane = 0

        while (
            lane < len(lane_rights["top"])
            and midpoint - estimated_width / 2 <= lane_rights["top"][lane] + 12
        ):
            lane += 1

        if lane == len(lane_rights["top"]):
            lane_rights["top"].append(midpoint + estimated_width / 2)
        else:
            lane_rights["top"][lane] = midpoint + estimated_width / 2

        entries.append(
            {
                "parts": [],
                "strand": 0,
                "label": site["label"],
                "color": site["color"],
                "midpoint": midpoint,
                "side": "top",
                "lane": lane,
                "site": site,
            }
        )

    top_count = max(1, len(lane_rights["top"]))
    bottom_count = max(1, len(lane_rights["bottom"]))
    import textwrap
    title_lines = textwrap.wrap(
        str(title or "Sequence map"),
        width=max(20, int((width - 60) / 15)),
        break_long_words=True,
    )
    title_extra = max(0, len(title_lines) - 1) * 30
    baseline = max(175.0, 88.0 + top_count * 24.0) + title_extra
    height = max(height, int(baseline + 98 + bottom_count * 24))
    output_dpi = 600 if int(dpi) >= 600 else 300
    scale = output_dpi / 100.0
    image = Image.new("RGB", (int(width * scale), int(height * scale)), "#FCFDFA")
    draw = ImageDraw.Draw(image)
    title_font = _load_font(24 * scale)
    label_font = _load_font(14 * scale)
    tick_font = _load_font(12 * scale)
    draw.multiline_text(
        (width * scale / 2, (24 + title_extra / 2) * scale),
        _raster_text("\n".join(title_lines), title_font),
        fill="#203038",
        font=title_font,
        anchor="mm",
        align="center",
    )
    draw.line(
        (x0 * scale, baseline * scale, x1 * scale, baseline * scale),
        fill=COLORS["backbone"],
        width=max(3, int(4 * scale)),
    )
    for entry in entries:
        if "site" in entry:
            site_x = entry["midpoint"] * scale
            draw.line(
                (site_x, (baseline - 13) * scale, site_x, (baseline + 13) * scale),
                fill=entry["color"],
                width=max(2, int(2.5 * scale)),
            )
            leader_start = baseline - 13
        else:
            for start, end, part_strand in entry["parts"]:
                strand = part_strand or entry["strand"]
                start_x = (x0 + start * bp_scale) * scale
                end_x = (x0 + end * bp_scale) * scale
                feature_y = (baseline - 20 if strand >= 0 else baseline + 20) * scale
                arrow_height = 8 * scale
                if strand > 0:
                    tip = min(12 * scale, max(5 * scale, (end_x - start_x) * 0.25))
                    points = [
                        (start_x, feature_y - arrow_height),
                        (max(start_x, end_x - tip), feature_y - arrow_height),
                        (end_x, feature_y),
                        (max(start_x, end_x - tip), feature_y + arrow_height),
                        (start_x, feature_y + arrow_height),
                    ]
                elif strand < 0:
                    tip = min(12 * scale, max(5 * scale, (end_x - start_x) * 0.25))
                    points = [
                        (end_x, feature_y - arrow_height),
                        (min(end_x, start_x + tip), feature_y - arrow_height),
                        (start_x, feature_y),
                        (min(end_x, start_x + tip), feature_y + arrow_height),
                        (end_x, feature_y + arrow_height),
                    ]
                else:
                    points = [
                        (start_x, feature_y - arrow_height),
                        (end_x, feature_y - arrow_height),
                        (end_x, feature_y + arrow_height),
                        (start_x, feature_y + arrow_height),
                    ]
                draw.polygon(points, fill=entry["color"])
            leader_start = baseline - 29 if entry["side"] == "top" else baseline + 29

        if entry["side"] == "top":
            label_y = 68 + title_extra + entry["lane"] * 24
            leader_end = label_y + 7
        else:
            label_y = baseline + 65 + entry["lane"] * 24
            leader_end = label_y - 10
        draw.line(
            (
                entry["midpoint"] * scale,
                leader_start * scale,
                entry["midpoint"] * scale,
                leader_end * scale,
            ),
            fill="#9AA3AD",
            width=max(1, int(scale)),
        )
        draw.text(
            (entry["midpoint"] * scale, label_y * scale),
            _raster_text(entry["label"], label_font),
            fill="#30343B",
            font=label_font,
            anchor="mm",
        )

    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + (x1 - x0) * fraction
        draw.line(
            (x * scale, (baseline - 7) * scale, x * scale, (baseline + 7) * scale),
            fill="#606872",
            width=max(1, int(scale)),
        )
        coordinate = 1 if fraction == 0 else round(length * fraction)
        draw.text(
            (x * scale, (height - 15) * scale),
            f"{coordinate:,}",
            fill="#606872",
            font=tick_font,
            anchor="mm",
        )
    output = io.BytesIO()
    format_name = str(fmt or "PNG").upper()
    if format_name not in {"PNG", "TIFF", "TIF"}:
        raise ValueError("Linear maps support PNG or TIFF.")
    if format_name in {"TIFF", "TIF"}:
        image.save(output, format="TIFF", dpi=(output_dpi, output_dpi), compression="tiff_lzw")
    else:
        image.save(output, format="PNG", dpi=(output_dpi, output_dpi), optimize=True)
    return output.getvalue()


def final_map_artifacts(length, features, title, *, topology="circular", restriction_sites=None, dpi=600):
    """Return the exported TIFF and a pixel-identical PNG display preview."""
    from PIL import Image

    from cloneone.services.export_branding import brand_export

    if topology not in {"circular", "linear"}:
        raise ValueError("Choose circular or linear map topology.")
    renderer = plasmid_raster if topology == "circular" else linear_map_raster
    raw = renderer(
        length,
        features=features,
        title=title,
        restriction_sites=restriction_sites,
        dpi=dpi,
        fmt="TIFF",
    )
    tiff = brand_export(
        raw,
        file_name="final_map.tiff",
        mime="image/tiff",
        tool="Final Construct Validation",
    )
    with Image.open(io.BytesIO(tiff)) as source:
        image = source.convert("RGB")
        encoded = io.BytesIO()
        image.save(
            encoded,
            format="TIFF",
            compression="tiff_lzw",
            dpi=(dpi, dpi),
            description=str(source.tag_v2.get(270, "")),
        )
        tiff = encoded.getvalue()
    with Image.open(io.BytesIO(tiff)) as source:
        image = source.convert("RGB")
        preview = io.BytesIO()
        image.save(preview, format="PNG")
        width, height = image.size
    return {
        "tiff": tiff,
        "preview_png": preview.getvalue(),
        "width": width,
        "height": height,
        "dpi": dpi,
    }


def sequence_window_html(sequence,start0,end0,signals=None,bases_per_line=60):
    seq=(sequence or "").upper();start0=max(0,start0);end0=min(len(seq),end0); signals=signals or []
    signal_map={}
    for sig in signals:
        p0=int(sig["position"])-1
        for p in range(max(start0,p0),min(end0,int(sig.get("end",p0+3)))):signal_map[p]=sig
    lines=[]
    for line_start in range(start0,end0,bases_per_line):
        line_end=min(end0,line_start+bases_per_line);chunks=[]
        for p in range(line_start,line_end):
            b=html.escape(seq[p]);sig=signal_map.get(p)
            if sig and sig.get("kind")=="start":b=f'<span style="background:#D9EAD3;color:#21610B;font-weight:700">{b}</span>'
            elif sig and sig.get("kind")=="stop":b=f'<span style="background:#F4CCCC;color:#990000;font-weight:700">{b}</span>'
            elif sig:
                bg={"goi":"#BEDBFF","feature":"#D9EAD3","restriction":"#FFD18C"}.get(sig.get("kind"),"#EDF2F7")
                b=f'<mark title="{html.escape(str(sig.get("label","feature")),quote=True)}" style="background:{bg};color:#152739">{b}</mark>'
            chunks.append(b)
        spaced=''.join(chunks)
        lines.append(f'<div><span style="display:inline-block;width:72px;color:#697386">{line_start+1:>7}</span><span>{spaced}</span><span style="display:inline-block;margin-left:12px;color:#697386">{line_end}</span></div>')
    return '<div style="font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:14px;line-height:1.65;overflow-x:auto;white-space:nowrap;border:1px solid #E1E5EA;border-radius:8px;padding:10px;background:#FBFCFE">'+''.join(lines)+'</div>'


def translation_review_html(protein, sequence_length, frame, features, goi_id=None):
    """Read-only wrapped translation with feature coverage in the selected frame."""
    strand=-1 if frame.startswith('-') else 1;offset=int(frame[1:])-1
    marks=[None]*len(protein)
    for feature in sorted(features or [],key=lambda f:f.get('review_id')==goi_id):
        if str(feature.get('type','')).lower() not in {'cds','gene','orf'} and feature.get('review_id')!=goi_id:continue
        for part in feature.get('parts') or [feature]:
            a,b=int(part['start']),int(part['end'])
            if strand==-1:a,b=sequence_length-b,sequence_length-a
            lo=max(0,(a-offset)//3);hi=min(len(protein),(b-offset+2)//3)
            for i in range(lo,hi):marks[i]=feature
    lines=[]
    for start in range(0,len(protein),50):
        cells=[];i=start
        while i<min(start+50,len(protein)):
            f=marks[i];stop=protein[i]=='*';end=i+1
            while end<min(start+50,len(protein)) and marks[end] is f and (protein[end]=='*')==stop:end+=1
            aa=html.escape(protein[i:end]);bp=offset+i*3;bp_end=offset+end*3
            coords=f'{bp+1}–{bp_end}' if strand==1 else f'{sequence_length-bp}–{sequence_length-bp_end+1}'
            bg='#F4CCCC' if protein[i]=='*' else ('#BEDBFF' if f and f.get('review_id')==goi_id else '#D9EAD3' if f else 'transparent')
            title=html.escape(f"DNA {coords}; {f.get('label','') if f else ''}",quote=True)
            cells.append(f'<span title="{title}" style="background:{bg};color:#152739">{aa}</span>');i=end
        lines.append(f'<div><span style="color:#607080">{start+1:>6} </span>'+''.join(cells)+'</div>')
    body=''.join(lines) or 'Update Translation to display the current selected frame.'
    return '<div style="min-height:310px;max-height:350px;overflow:auto;border:1px solid #BAC4D0;border-radius:7px;padding:10px;background:#FBFCFE;font:14px/1.8 ui-monospace,monospace;white-space:pre">'+body+'</div>'


def protein_window_html(translation):
    codons=translation.get("codons",[]) if translation else []
    if not codons:return '<div style="color:#697386">No complete codons in this window/frame.</div>'
    cells=[]
    for c in codons:
        kind=c.get("kind","");bg="#D9EAD3" if kind=="start" else ("#F4CCCC" if kind=="stop" else "#F4F6F8")
        fg="#21610B" if kind=="start" else ("#990000" if kind=="stop" else "#343A40")
        label="START" if kind=="start" else ("STOP" if kind=="stop" else "")
        cells.append(f'<span title="bp {c["position"]}: {c["codon"]}" style="display:inline-block;min-width:27px;text-align:center;margin:1px;padding:3px;border-radius:4px;background:{bg};color:{fg};font-family:monospace;font-weight:{"700" if kind else "500"}">{html.escape(c["aa"])}<small style="display:block;font:8px Arial">{label}</small></span>')
    return '<div style="border:1px solid #E1E5EA;border-radius:8px;padding:10px;max-height:230px;overflow:auto">'+''.join(cells)+'</div>'

def coverage_svg(depth,width=950,height=180):
    if not depth:return "<div>No coverage data</div>"
    maxd=max(depth) or 1;x0=45;x1=width-25;y0=20;y1=height-35
    sx=(x1-x0)/max(1,len(depth)-1)
    pts=[]
    for i,d in enumerate(depth):
        x=x0+i*sx;y=y1-(d/maxd)*(y1-y0)
        pts.append(f"{x:.1f},{y:.1f}")
    return (
        f'<svg viewBox="0 0 {width} {height}" width="100%">'
        f'<line x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}" stroke="#999"/>'
        f'<polyline points="{" ".join(pts)}" fill="none" stroke="#2F80ED" stroke-width="2"/>'
        f'<text x="{x0}" y="14" font-size="11" font-family="Arial">max {maxd}x</text>'
        f'<text x="{x0}" y="{height-8}" font-size="10" font-family="Arial">1</text>'
        f'<text x="{x1}" y="{height-8}" text-anchor="end" font-size="10" font-family="Arial">{len(depth):,}</text>'
        '</svg>'
    )

def sanger_tracks_svg(reference_length,alignments,insert_start=None,insert_end=None,width=950,row_height=26):
    x0=120;x1=width-30
    scale=(x1-x0)/max(1,reference_length)
    height=70+row_height*max(1,len(alignments))
    svg=[f'<svg viewBox="0 0 {width} {height}" width="100%">']
    y0=34
    svg.append(f'<line x1="{x0}" y1="{y0}" x2="{x1}" y2="{y0}" stroke="#888" stroke-width="3"/>')
    if insert_start is not None and insert_end is not None:
        xs=x0+insert_start*scale;xe=x0+insert_end*scale
        svg.append(f'<line x1="{xs}" y1="{y0}" x2="{xe}" y2="{y0}" stroke="{COLORS["insert"]}" stroke-width="8"/>')
        svg.append(f'<text x="{(xs+xe)/2}" y="{y0-10}" text-anchor="middle" font-size="11" font-family="Arial">INSERT</text>')
    for idx,a in enumerate(alignments):
        y=y0+30+idx*row_height
        xs=x0+a.ref_start*scale;xe=x0+a.ref_end*scale
        color="#2F80ED" if a.orientation=="Forward" else "#27AE60"
        svg.append(f'<text x="{x0-8}" y="{y+4}" text-anchor="end" font-size="10" font-family="Arial">{html.escape(a.name[:24])}</text>')
        svg.append(f'<line x1="{xs}" y1="{y}" x2="{xe}" y2="{y}" stroke="{color}" stroke-width="6" stroke-linecap="round"/>')
        arrow_x=xe if a.orientation=="Forward" else xs
        svg.append(f'<circle cx="{arrow_x}" cy="{y}" r="4" fill="{color}"/>')
    svg.append(f'<text x="{x0}" y="{height-8}" font-size="10" font-family="Arial">1</text>')
    svg.append(f'<text x="{x1}" y="{height-8}" text-anchor="end" font-size="10" font-family="Arial">{reference_length:,}</text>')
    svg.append('</svg>')
    return "".join(svg)
