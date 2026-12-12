"""Geometry for circular and linear maps. No drawing; the Qt views paint these shapes."""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass

from cloneone.core.contracts import SequenceDocument

TYPE_COLOURS = {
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

# Names in GenBank and SnapGene files. TcR is the tetracycline-resistance marker;
# TetR is the Tet repressor, so it is a regulator.
_REGULATOR_WORDS = {"laci", "laciq", "tetr", "arac", "repressor"}
_MARKER_WORDS = {
    "ampr", "kanr", "cmr", "tcr", "smr", "specr", "hyg", "hygr", "hph", "neo", "neor",
    "nptii", "puro", "puror", "bla", "zeocin", "bleor",
}  # fmt: skip
_TAG_WORDS = {
    "his", "6xhis", "8xhis", "10xhis", "flag", "3xflag", "myc", "ha", "gst", "mbp",
    "strep", "strepii", "v5", "tag",
}  # fmt: skip
_TYPE_KEYS = {
    "cds": "cds",
    "gene": "cds",
    "promoter": "promoter",
    "-10_signal": "promoter",
    "-35_signal": "promoter",
    "terminator": "terminator",
    "rep_origin": "origin",
    "origin": "origin",
    "orit": "origin",
    "primer_bind": "primer",
    "primer": "primer",
}


def _qualifier(feature: dict, key: str) -> str:
    values = (feature.get("qualifiers") or {}).get(key) or []
    if isinstance(values, str):
        return values
    return str(values[0]) if values else ""


def feature_label(feature: dict) -> str:
    """What the record calls this feature: its label, gene, product or note."""

    for value in (
        feature.get("label"),
        _qualifier(feature, "label"),
        _qualifier(feature, "gene"),
        _qualifier(feature, "product"),
        _qualifier(feature, "note"),
    ):
        if value and str(value).strip():
            return str(value).strip()
    return str(feature.get("type") or "feature")


# How long a name may be before a map stops being able to draw it. GenBank's
# /note is free text, and parsers hand it over as the feature's label when
# there is nothing better: in a real vector record it holds whole sentences.
# Drawn beside an arrow, a sentence is not a label — it is a paragraph, and
# forty of them squeeze the map down to a ring the size of a coin.
MAX_MAP_LABEL = 28
# Qualifiers that hold a name rather than a description, in the order a map
# would rather have them.
_NAME_QUALIFIERS = (
    "gene",
    "locus_tag",
    "product",
    "bound_moiety",
    "regulatory_class",
    "standard_name",
)


def map_label(feature: dict) -> str:
    """A name short enough to draw on a map, with the record left as it is.

    The full text is still the feature's label everywhere it has room — the
    features table, the search, the panel beside the map. Only the drawing
    falls back, and it falls back to a name the record already holds, or to
    the feature's own type, rather than to a sentence cut in half.
    """

    label = feature_label(feature)
    if len(label) <= MAX_MAP_LABEL:
        return label
    for key in _NAME_QUALIFIERS:
        value = _qualifier(feature, key).strip()
        if value and len(value) <= MAX_MAP_LABEL:
            return value
    return str(feature.get("type") or "feature")


def colour_key(feature: dict) -> str:
    """Colour group for a feature, from its name first and its GenBank type second."""
    feature_type = str(feature.get("type") or "").lower()
    text = " ".join(
        value
        for value in (
            str(feature.get("label") or ""),
            _qualifier(feature, "label"),
            _qualifier(feature, "gene"),
            _qualifier(feature, "product"),
        )
        if value
    ).lower()
    words = set(re.split(r"[^a-z0-9]+", text)) - {""}
    if words & _REGULATOR_WORDS:
        return "regulator"
    if words & _MARKER_WORDS or "resistance" in text:
        return "marker"
    if feature_type == "sig_peptide" or words & _TAG_WORDS:
        return "tag"
    if feature_type == "restriction_site" or (
        feature_type == "misc_feature"
        and ("mcs" in words or "cloning site" in text or "multiple cloning" in text)
    ):
        return "site"
    return _TYPE_KEYS.get(feature_type, "region")


@dataclass(frozen=True)
class FeatureSpan:
    label: str
    colour_key: str
    start: int
    end: int
    strand: int
    parts: tuple[tuple[int, int], ...]
    # Where this feature sits in the record it was read from, so that a click
    # on the map can be answered with the feature itself and not a copy of it.
    index: int = -1
    # What the record calls it, which may be too long to draw but is what a
    # reader wants when they point at an arrow that could not be labelled.
    full_label: str = ""


def feature_spans(document: SequenceDocument) -> list[FeatureSpan]:
    """Map features of a parsed document; coordinates stay 0-based with exclusive ends."""
    spans = []
    for position, feature in enumerate(document.features):
        if str(feature.get("type") or "").lower() == "source":
            continue
        start, end = int(feature.get("start", 0)), int(feature.get("end", 0))
        parts = tuple(
            (int(part["start"]), int(part["end"]))
            for part in feature.get("parts") or []
            if "start" in part and "end" in part
        ) or ((start, end),)
        strand = feature.get("strand")
        spans.append(
            FeatureSpan(
                label=map_label(feature),
                colour_key=colour_key(feature),
                start=start,
                end=end,
                strand=strand if strand in (1, -1) else 0,
                parts=parts,
                index=position,
                full_label=feature_label(feature),
            )
        )
    return spans


@dataclass(frozen=True)
class CircularFeature:
    span: FeatureSpan
    segments: tuple[tuple[float, float], ...]
    label_x: float
    label_y: float
    anchor: str
    leader: tuple[float, float, float, float]
    # False where the map had no room for this one's name. The arc is still
    # drawn, and the name is still the record's; only the writing is left out.
    labelled: bool = True


def covered_bases(span: FeatureSpan) -> int:
    """How much sequence a feature actually covers, its origin join included."""

    return sum(max(0, end - start) for start, end in span.parts) or 1


def _middle_position(parts: Sequence[tuple[int, int]], length: int) -> float:
    half = sum(max(0, end - start) for start, end in parts) / 2
    for start, end in parts:
        size = max(0, end - start)
        if half <= size:
            return (start + half) % length
        half -= size
    return float(parts[0][0])


def circular_layout(
    spans: Sequence[FeatureSpan],
    length: int,
    *,
    radius: float = 110.0,
    label_radius: float = 142.0,
    min_gap: float = 17.0,
    label_limit: int | None = None,
) -> list[CircularFeature]:
    """Arcs (radians clockwise from 12 o'clock) and non-overlapping labels around a centre.

    Labels are pushed apart until none overlaps, so a record with forty of them
    builds a column of names far taller than the ring, and a map scaled to fit
    that column leaves the ring the size of a coin. ``label_limit`` says how
    many names there is room for: the largest features keep theirs, the rest
    are drawn as arcs without one. Nothing is hidden — every feature is still
    on the map, still clickable, and still named when the map is zoomed into.
    """

    if length <= 0:
        return []
    full = 2 * math.pi
    named = set(range(len(spans)))
    if label_limit is not None and label_limit < len(spans):
        by_size = sorted(range(len(spans)), key=lambda i: covered_bases(spans[i]), reverse=True)
        named = set(by_size[: max(0, label_limit)])
    placed = []
    for position, item in enumerate(spans):
        segments = tuple((start / length * full, end / length * full) for start, end in item.parts)
        middle = _middle_position(item.parts, length) / length * full
        placed.append(
            {
                "span": item,
                "segments": segments,
                "angle": middle,
                "right": math.sin(middle) >= 0,
                "y": -math.cos(middle) * label_radius,
                "labelled": position in named,
            }
        )
    for side in (True, False):
        previous = -math.inf
        on_this_side = (p for p in placed if p["right"] is side and p["labelled"])
        for entry in sorted(on_this_side, key=lambda p: p["y"]):
            entry["y"] = max(entry["y"], previous + min_gap)
            previous = entry["y"]
    clearance = label_radius + 8
    edge = radius + 9
    features = []
    for entry in placed:
        angle, y = entry["angle"], entry["y"]
        if not entry["labelled"]:
            features.append(
                CircularFeature(
                    span=entry["span"],
                    segments=entry["segments"],
                    label_x=0.0,
                    label_y=0.0,
                    anchor="start",
                    leader=(0.0, 0.0, 0.0, 0.0),
                    labelled=False,
                )
            )
            continue
        dx = max(abs(math.sin(angle)) * label_radius, math.sqrt(max(0.0, clearance**2 - y**2)))
        x = dx if entry["right"] else -dx
        leader_end_x = x - 4 if entry["right"] else x + 4
        features.append(
            CircularFeature(
                span=entry["span"],
                segments=entry["segments"],
                label_x=x,
                label_y=y,
                anchor="start" if entry["right"] else "end",
                leader=(edge * math.sin(angle), -edge * math.cos(angle), leader_end_x, y - 4),
            )
        )
    return features


@dataclass(frozen=True)
class LinearFeature:
    span: FeatureSpan
    lane: int
    x0: float
    x1: float
    label_right_aligned: bool
    # A feature that crosses the origin is drawn as more than one bar; the
    # name belongs to the feature, so only one bar carries it.
    labelled: bool = True


def site_pieces(start: int, end: int, length: int) -> list[tuple[int, int]]:
    """The stretches of sequence a restriction site covers.

    A site that crosses the origin is two stretches, the same way a feature
    that crosses it is: a recognition sequence can begin near the last base of
    a plasmid and finish just after the first, and marking only the part before
    the origin leaves the rest of it unmarked. ``end`` is the site's end
    unwrapped, so it runs past ``length`` where the site wraps.
    """

    if length <= 0 or end <= start:
        return []
    if end <= length:
        return [(start, end)]
    return [(start, length), (0, min(end - length, start))]


def normalised_site(start: int, end: int, length: int) -> tuple[int, int] | None:
    """A site as the views hold it: start inside the molecule, end possibly past it.

    Keeping ``end`` unwrapped is what lets the views tell a wrapping site from
    one that merely reaches the last base, and the midpoint of a wrapping site
    be worked out at all. A site longer than the molecule is clipped to it.
    """

    if length <= 0:
        return None
    low, high = sorted((int(start), int(end)))
    span = min(high - low, length)
    if span <= 0:
        return None
    return low % length, low % length + span


def linear_layout(
    spans: Sequence[FeatureSpan], length: int, *, width_px: float, char_px: float = 7.0
) -> list[LinearFeature]:
    """Bars as fractions of the width, in lanes so that bars and labels never overlap.

    A feature that crosses the origin is two stretches of sequence, not one
    run from its lowest coordinate to its highest. Drawn as a single bar it
    would stretch the length of the molecule and say something untrue about
    it, so each part is drawn as its own bar, all of them on the one lane the
    feature was given, with the name written once.
    """

    if length <= 0 or width_px <= 0:
        return []
    min_width = 4.0 / width_px
    gap = 8.0 / width_px
    lanes: list[list[tuple[float, float]]] = []
    features = []
    for item in sorted(spans, key=lambda s: s.end - s.start, reverse=True):
        parts = item.parts or ((item.start, item.end),)
        bars = []
        for start, end in parts:
            x0 = max(0.0, start / length)
            x1 = min(1.0, max(end / length, x0 + min_width))
            bars.append((x0, x1))
        # The name goes against the longest piece, which is the one with room.
        label_at = max(range(len(bars)), key=lambda index: bars[index][1] - bars[index][0])
        label_width = (len(item.label) + 2) * char_px / width_px
        right_aligned = bars[label_at][0] > 0.55
        claims = []
        for index, (x0, x1) in enumerate(bars):
            if index != label_at:
                claims.append((x0, x1))
            elif right_aligned:
                claims.append((min(x0, x1 - label_width), x1))
            else:
                claims.append((x0, max(x1, x0 + label_width)))
        lane = 0
        while lane < len(lanes) and any(
            not (high + gap < other_low or low > other_high + gap)
            for low, high in claims
            for other_low, other_high in lanes[lane]
        ):
            lane += 1
        if lane == len(lanes):
            lanes.append([])
        lanes[lane].extend(claims)
        for index, (x0, x1) in enumerate(bars):
            features.append(
                LinearFeature(
                    item,
                    lane,
                    x0,
                    x1,
                    right_aligned and index == label_at,
                    index == label_at,
                )
            )
    return features
