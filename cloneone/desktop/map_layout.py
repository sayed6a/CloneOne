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


def feature_spans(document: SequenceDocument) -> list[FeatureSpan]:
    """Map features of a parsed document; coordinates stay 0-based with exclusive ends."""
    spans = []
    for feature in document.features:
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
                label=feature_label(feature),
                colour_key=colour_key(feature),
                start=start,
                end=end,
                strand=strand if strand in (1, -1) else 0,
                parts=parts,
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
) -> list[CircularFeature]:
    """Arcs (radians clockwise from 12 o'clock) and non-overlapping labels around a centre."""
    if length <= 0:
        return []
    full = 2 * math.pi
    placed = []
    for item in spans:
        segments = tuple((start / length * full, end / length * full) for start, end in item.parts)
        middle = _middle_position(item.parts, length) / length * full
        placed.append(
            {
                "span": item,
                "segments": segments,
                "angle": middle,
                "right": math.sin(middle) >= 0,
                "y": -math.cos(middle) * label_radius,
            }
        )
    for side in (True, False):
        previous = -math.inf
        for entry in sorted((p for p in placed if p["right"] is side), key=lambda p: p["y"]):
            entry["y"] = max(entry["y"], previous + min_gap)
            previous = entry["y"]
    clearance = label_radius + 8
    edge = radius + 9
    features = []
    for entry in placed:
        angle, y = entry["angle"], entry["y"]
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


def linear_layout(
    spans: Sequence[FeatureSpan], length: int, *, width_px: float, char_px: float = 7.0
) -> list[LinearFeature]:
    """Bars as fractions of the width, in lanes so that bars and labels never overlap."""
    if length <= 0 or width_px <= 0:
        return []
    min_width = 4.0 / width_px
    lanes: list[list[tuple[float, float]]] = []
    features = []
    for item in sorted(spans, key=lambda s: s.end - s.start, reverse=True):
        x0 = max(0.0, item.start / length)
        x1 = min(1.0, max(item.end / length, x0 + min_width))
        right_aligned = x0 > 0.55
        label_width = (len(item.label) + 2) * char_px / width_px
        low = min(x0, x1 - label_width) if right_aligned else x0
        high = x1 if right_aligned else max(x1, x0 + label_width)
        gap = 8.0 / width_px
        lane = 0
        while lane < len(lanes) and any(
            not (high + gap < other_low or low > other_high + gap)
            for other_low, other_high in lanes[lane]
        ):
            lane += 1
        if lane == len(lanes):
            lanes.append([])
        lanes[lane].append((low, high))
        features.append(LinearFeature(item, lane, x0, x1, right_aligned))
    return features
