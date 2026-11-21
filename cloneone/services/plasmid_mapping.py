"""Annotation-preserving plasmid mapping, feature editing and exports."""

from __future__ import annotations

import csv
import io
import json
import re
from collections.abc import Iterable
from copy import deepcopy

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature, BeforePosition, AfterPosition
from Bio.SeqRecord import SeqRecord
from PIL import Image, ImageDraw, ImageFont

from cloneone import __version__
from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from visualization import linear_map_raster, linear_map_svg, plasmid_raster, plasmid_svg

INSDC_FEATURE_TABLE_URL = "https://www.insdc.org/submitting-standards/feature-table/"
NCBI_GENBANK_URL = "https://www.ncbi.nlm.nih.gov/genbank/"

FEATURE_CATEGORIES = (
    "CDS",
    "promoter",
    "terminator",
    "origin",
    "marker",
    "MCS",
    "restriction site",
    "tag",
    "signal",
    "regulatory",
    "user-defined",
    "other",
)

CATEGORY_COLORS = {
    "CDS": "#5F8192",
    "promoter": "#8A7196",
    "terminator": "#8A7196",
    "origin": "#B38E46",
    "marker": "#64896B",
    "MCS": "#69767C",
    "restriction site": "#69767C",
    "tag": "#8A7196",
    "signal": "#5F8192",
    "regulatory": "#8A7196",
    "user-defined": "#69767C",
    "other": "#69767C",
}

_HEX_COLOUR = re.compile(r"^#[0-9A-Fa-f]{6}$")


def _validate_document(document: SequenceDocument) -> None:
    if not isinstance(document, SequenceDocument):
        raise TypeError("Illustrate Plasmid/Vector/Multiple CDS requires a SequenceDocument.")
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("Illustrate Plasmid/Vector/Multiple CDS accepts DNA input only.")
    if not document.is_valid:
        raise ValueError("The DNA input contains validation errors.")
    if not document.sequence:
        raise ValueError("The DNA sequence is empty.")


def _infer_category(feature: dict) -> str:
    explicit = str(feature.get("category") or "").strip()
    if explicit in FEATURE_CATEGORIES:
        return explicit
    qualifier_values = (feature.get("qualifiers") or {}).get("cloneone_category") or []
    qualifier_category = str(qualifier_values[0]).strip() if qualifier_values else ""
    if qualifier_category in FEATURE_CATEGORIES:
        return qualifier_category
    feature_type = str(feature.get("type") or "").lower()
    label = str(feature.get("label") or "").lower()
    token = f"{feature_type} {label}"
    if feature_type == "cds":
        return "CDS"
    if "promoter" in token:
        return "promoter"
    if "terminator" in token:
        return "terminator"
    if "origin" in token or "rep_origin" in token or re.search(r"\bori\b", token):
        return "origin"
    if "multiple cloning" in token or re.search(r"\bmcs\b", token):
        return "MCS"
    if feature_type in {"restriction_site", "protein_bind"} and "restriction" in token:
        return "restriction site"
    if any(value in token for value in ("resistance", "selectable", "marker", "antibiotic")):
        return "marker"
    if any(value in token for value in ("tag", "his6", "flag", "myc", "ha-tag")):
        return "tag"
    if any(value in token for value in ("signal peptide", "transit peptide", "localization signal")):
        return "signal"
    if feature_type in {"regulatory", "enhancer", "attenuator", "operator"}:
        return "regulatory"
    if str(feature.get("source") or "") == "user":
        return "user-defined"
    return "other"


def _feature_parts(feature: dict, sequence_length: int) -> list[dict]:
    source_parts = feature.get("parts") or [
        {
            "start": feature.get("start", 0),
            "end": feature.get("end", sequence_length),
            "strand": feature.get("strand"),
        }
    ]
    parts: list[dict] = []
    for source in source_parts:
        start = max(0, min(sequence_length, int(source.get("start", 0) or 0)))
        end = max(0, min(sequence_length, int(source.get("end", 0) or 0)))
        if end <= start:
            continue
        strand = source.get("strand", feature.get("strand"))
        strand = int(strand) if strand in (-1, 1, "-1", "1") else None
        parts.append(
            {
                "start": start,
                "end": end,
                "strand": strand,
                "ref": source.get("ref"),
                "ref_db": source.get("ref_db"),
                "location": str(source.get("location") or ""),
                **{k:source[k] for k in ('start_fuzzy','end_fuzzy') if source.get(k)},
            }
        )
    return parts


def normalise_features(document: SequenceDocument) -> list[dict]:
    """Return editable canonical features while retaining source semantics."""
    _validate_document(document)
    output: list[dict] = []
    for index, source in enumerate(document.features, start=1):
        feature = deepcopy(source)
        parts = _feature_parts(feature, document.length)
        if not parts:
            continue
        category = _infer_category(feature)
        colour_values = (feature.get("qualifiers") or {}).get("cloneone_color") or []
        qualifier_colour = str(colour_values[0]).strip() if colour_values else ""
        colour = str(feature.get("color") or qualifier_colour or CATEGORY_COLORS[category])
        if not _HEX_COLOUR.fullmatch(colour):
            colour = CATEGORY_COLORS[category]
        strand = feature.get("strand")
        strand = int(strand) if strand in (-1, 1, "-1", "1") else None
        label = str(feature.get("label") or feature.get("type") or f"feature {index}")
        output.append(
            {
                **feature,
                "feature_id": str(feature.get("feature_id") or f"feature_{index}"),
                "label": label,
                "category": category,
                "color": colour.upper(),
                "strand": strand,
                "parts": parts,
                "start": min(part["start"] for part in parts),
                "end": max(part["end"] for part in parts),
                "is_compound": len(parts) > 1,
                "operator": feature.get("operator") if len(parts) > 1 else None,
                "qualifiers": deepcopy(feature.get("qualifiers") or {}),
                "source": str(feature.get("source") or "input_annotation"),
            }
        )
    return output


def apply_feature_edits(
    features: Iterable[dict],
    edits: Iterable[dict],
    *,
    sequence_length: int,
) -> tuple[list[dict], list[str]]:
    """Apply explicit table edits; coordinate edits intentionally simplify compounds."""
    edit_by_id = {str(edit.get("feature_id")): dict(edit) for edit in edits}
    updated: list[dict] = []
    warnings: list[str] = []
    for source in features:
        feature = deepcopy(source)
        edit = edit_by_id.get(str(feature.get("feature_id")))
        if not edit:
            updated.append(feature)
            continue
        label = str(edit.get("label", feature.get("label", ""))).strip()
        category = str(edit.get("category", feature.get("category", "other")))
        if category not in FEATURE_CATEGORIES:
            raise ValueError(f"Unknown feature category: {category}")
        colour = str(edit.get("color", feature.get("color", CATEGORY_COLORS[category]))).upper()
        if not _HEX_COLOUR.fullmatch(colour):
            raise ValueError(f"Feature colour must be a six-digit hex value: {colour}")
        strand_value = edit.get("strand", feature.get("strand"))
        strand = int(strand_value) if strand_value in (-1, 1, "-1", "1") else None
        start_0b = int(edit.get("start_0b", feature.get("start", 0)))
        end_0b = int(edit.get("end_0b", feature.get("end", sequence_length)))
        if not 0 <= start_0b < end_0b <= sequence_length:
            raise ValueError(
                f"Feature {feature.get('feature_id')} coordinates must satisfy 0 ≤ start < end ≤ {sequence_length}."
            )
        coordinates_changed = (
            start_0b != int(feature.get("start", 0))
            or end_0b != int(feature.get("end", sequence_length))
        )
        feature.update(
            {
                "label": label or str(feature.get("type") or "feature"),
                "category": category,
                "color": colour,
                "strand": strand,
                "start": start_0b,
                "end": end_0b,
            }
        )
        if coordinates_changed:
            if feature.get("is_compound") or len(feature.get("parts") or []) > 1:
                warnings.append(
                    f"{feature['label']}: coordinate editing replaced the original compound location "
                    "with one simple interval; the change was not inferred silently."
                )
            feature["parts"] = [
                {"start": start_0b, "end": end_0b, "strand": strand, "ref": None, "ref_db": None, "location": ""}
            ]
            feature["is_compound"] = False
            feature["operator"] = None
            feature["location"] = ""
        else:
            for part in feature.get("parts") or []:
                part["strand"] = strand
        qualifiers = deepcopy(feature.get("qualifiers") or {})
        qualifiers["label"] = [feature["label"]]
        qualifiers["cloneone_category"] = [category]
        qualifiers["cloneone_color"] = [colour]
        feature["qualifiers"] = qualifiers
        updated.append(feature)
    return updated, warnings


def add_user_feature(
    features: Iterable[dict],
    *,
    sequence_length: int,
    label: str,
    start_1b: int,
    end_1b: int,
    strand: int | None = 1,
    category: str = "user-defined",
    color: str | None = None,
) -> list[dict]:
    if category not in FEATURE_CATEGORIES:
        raise ValueError(f"Unknown feature category: {category}")
    start = int(start_1b) - 1
    end = int(end_1b)
    if not 0 <= start < end <= sequence_length:
        raise ValueError(f"Coordinates must be within 1–{sequence_length} and start ≤ end.")
    strand = int(strand) if strand in (-1, 1) else None
    colour = str(color or CATEGORY_COLORS[category]).upper()
    if not _HEX_COLOUR.fullmatch(colour):
        raise ValueError("Feature colour must be a six-digit hex value such as #5F8192.")
    output = [deepcopy(feature) for feature in features]
    used = {str(feature.get("feature_id")) for feature in output}
    number = 1
    while f"user_feature_{number}" in used:
        number += 1
    feature_id = f"user_feature_{number}"
    safe_label = str(label or "user feature").strip() or "user feature"
    output.append(
        {
            "feature_id": feature_id,
            "type": "misc_feature",
            "label": safe_label,
            "category": category,
            "color": colour,
            "start": start,
            "end": end,
            "strand": strand,
            "parts": [
                {"start": start, "end": end, "strand": strand, "ref": None, "ref_db": None, "location": ""}
            ],
            "qualifiers": {
                "label": [safe_label],
                "cloneone_category": [category],
                "cloneone_color": [colour],
                "note": ["User-defined in CloneOne plasmid/vector illustration tool."],
            },
            "operator": None,
            "is_compound": False,
            "location": "",
            "source": "user",
        }
    )
    return output


def restriction_overlay_features(site_rows: Iterable[dict]) -> list[dict]:
    output = []
    for index, site in enumerate(site_rows, start=1):
        start = int(site["recognition_start_0b"])
        end = start + len(str(site["recognition_site"]))
        raw_cut_0b = site.get("cut_boundary_0b")
        cut_0b = start if raw_cut_0b in (None, "") else int(raw_cut_0b)
        cut_label = str(site.get("cut_boundary") or f"after base {cut_0b}")
        output.append(
            {
                "feature_id": f"restriction_overlay_{index}",
                "type": "restriction_site",
                "label": f"{site['enzyme']} ({cut_label})",
                "enzyme": str(site["enzyme"]),
                "cut_boundary": cut_label,
                "cut_boundary_0b": cut_0b,
                "recognition_start_0b": int(site["recognition_start_0b"]),
                "category": "restriction site",
                "color": CATEGORY_COLORS["restriction site"],
                "start": start,
                "end": end,
                "strand": None,
                "parts": [{"start": start, "end": end, "strand": None}],
                "qualifiers": {
                    "label": [str(site["enzyme"])],
                    "recognition_site": [str(site["recognition_site"])],
                },
                "operator": None,
                "is_compound": False,
                "source": "restriction_mapper_overlay",
            }
        )
    return output


def restriction_sites_within_mcs(
    site_rows: Iterable[dict],
    features: Iterable[dict],
    *,
    sequence_length: int,
) -> list[dict]:
    """Return restriction hits whose recognition start lies in an annotated MCS.

    MCS coordinates are taken from the canonical feature parts so compound MCS
    annotations are handled without flattening their source geometry.
    """
    intervals: list[tuple[int, int]] = []
    for feature in features:
        if _infer_category(feature) != "MCS":
            continue
        intervals.extend(
            (int(part["start"]), int(part["end"]))
            for part in _feature_parts(feature, sequence_length)
        )
    if not intervals:
        return []
    return [
        deepcopy(site)
        for site in site_rows
        if any(
            start <= int(site.get("recognition_start_0b", -1)) < end
            for start, end in intervals
        )
    ]


def build_plasmid_map(
    document: SequenceDocument,
    *,
    features: Iterable[dict] | None = None,
    topology: str | None = None,
    edit_warnings: Iterable[str] = (),
) -> ResultEnvelope:
    _validate_document(document)
    resolved_topology = str(topology or document.topology or "linear").lower()
    if resolved_topology not in {"linear", "circular"}:
        raise ValueError("Topology must be linear or circular.")
    canonical = normalise_features(document) if features is None else [deepcopy(item) for item in features]
    has_source_metadata = bool(
        document.features
        or document.description
        or document.dbxrefs
        or {key: value for key, value in document.annotations.items() if key not in {"molecule_type", "topology"} and value}
    )
    warnings = list(edit_warnings)
    if not document.features:
        warnings.append(
            "No source feature annotations were present. The sequence map is valid, but biological feature meaning must be added manually or supplied in an annotated GenBank/SnapGene file."
        )
    return ResultEnvelope(
        tool_id="plasmid_mapper",
        method_version="2.14.1",
        input_ids=[document.record_id],
        settings={"topology": resolved_topology},
        results={
            "sequence_name": document.name,
            "sequence_length": document.length,
            "topology": resolved_topology,
            "features": canonical,
            "feature_count": len(canonical),
            "metadata_status": "present" if has_source_metadata else "absent",
            "source_format": document.source.format,
        },
        warnings=warnings,
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Map geometry and displayed coordinates are calculated directly from sequence length and feature intervals.",
                method="Deterministic circular/linear coordinate projection",
            ),
            EvidenceRecord(
                kind=EvidenceKind.DATABASE_ANNOTATION,
                statement="Imported feature types, locations, qualifiers and record metadata are source annotations, not CloneOne predictions.",
                method="CloneOne annotation-aware parser adapter",
                limitations="Annotations are only as reliable and current as the uploaded source record.",
            ),
        ],
        references=[
            ReferenceRecord(
                source_id="insdc-feature-table",
                title="INSDC Feature Table Definition",
                url=INSDC_FEATURE_TABLE_URL,
            ),
            ReferenceRecord(
                source_id="ncbi-genbank",
                title="NCBI GenBank overview",
                url=NCBI_GENBANK_URL,
            ),
        ],
        export_targets=["PNG", "GenBank"],
        handoff_targets=[
            "Find Restriction Sites & Map",
            "Design Primers",
            "Design and Generate Plasmid/Vector",
        ],
    )


def _location_from_feature(feature: dict, sequence_length: int):
    parts = _feature_parts(feature, sequence_length)
    if not parts:
        return None
    position_types={'BeforePosition':BeforePosition,'AfterPosition':AfterPosition}
    locations = [
        FeatureLocation(
            position_types.get(part.get('start_fuzzy'),int)(part['start']),
            position_types.get(part.get('end_fuzzy'),int)(part['end']),
            strand=part["strand"],
            ref=part.get("ref") or None,
            ref_db=part.get("ref_db") or None,
        )
        for part in parts
    ]
    if len(locations) == 1:
        return locations[0]
    operator = str(feature.get("operator") or "join")
    if operator not in {"join", "order", "bond"}:
        operator = "join"
    return CompoundLocation(locations, operator=operator)


def genbank_export(
    document: SequenceDocument,
    features: Iterable[dict],
    *,
    name: str | None = None,
    topology: str | None = None,
) -> str:
    """Write an annotated GenBank record with compound locations intact."""
    _validate_document(document)
    record_name = str(name or document.name or "CloneOne_record").strip() or "CloneOne_record"
    identifier = re.sub(r"[^A-Za-z0-9_.-]", "_", record_name)[:40] or "CloneOne_record"
    record = SeqRecord(
        Seq(document.sequence),
        id=identifier,
        name=identifier[:16],
        description=(
            document.description
            # The version that wrote the file, not the one that wrote this line:
            # exported records carried "2.14.1" long after 2.14.1.
            or f"Annotated by CloneOne {__version__} Illustrate Plasmid/Vector/Multiple CDS"
        ),
    )
    record.dbxrefs = list(document.dbxrefs)
    annotations = deepcopy(document.annotations)
    annotations["molecule_type"] = "DNA"
    annotations["topology"] = str(topology or document.topology or "linear").lower()
    # The writer expects structured Reference objects; the parser contract stores
    # text-safe metadata, so retain textual references in the comment instead.
    references = annotations.pop("references", None)
    if references:
        existing_comment = str(annotations.get("comment") or "")
        annotations["comment"] = (existing_comment + "\nSource references: " + str(references)).strip()
    for list_key in ("taxonomy", "keywords", "accessions"):
        value = annotations.get(list_key)
        if isinstance(value, str):
            annotations[list_key] = [item.strip() for item in value.split(";") if item.strip()]
    if isinstance(annotations.get("sequence_version"), str):
        try:
            annotations["sequence_version"] = int(annotations["sequence_version"])
        except ValueError:
            annotations.pop("sequence_version", None)
    record.annotations = annotations
    for feature in features:
        location = _location_from_feature(feature, document.length)
        if location is None:
            continue
        qualifiers = deepcopy(feature.get("qualifiers") or {})
        qualifiers = {
            str(key): [str(item) for item in (value if isinstance(value, (list, tuple)) else [value])]
            for key, value in qualifiers.items()
            if value is not None
        }
        label = str(feature.get("label") or feature.get("type") or "feature")
        qualifiers["label"] = [label]
        qualifiers["cloneone_category"] = [str(feature.get("category") or _infer_category(feature))]
        qualifiers["cloneone_color"] = [str(feature.get("color") or CATEGORY_COLORS[_infer_category(feature)])]
        record.features.append(
            SeqFeature(
                location=location,
                type=str(feature.get("type") or "misc_feature"),
                qualifiers=qualifiers,
            )
        )
    output = io.StringIO()
    SeqIO.write(record, output, "genbank")
    return output.getvalue()


def feature_table_csv(features: Iterable[dict]) -> str:
    output = io.StringIO()
    fields = [
        "feature_id",
        "label",
        "type",
        "category",
        "start_1b",
        "end_1b_inclusive",
        "strand",
        "color",
        "compound",
        "operator",
        "parts_0b_half_open",
        "qualifiers_json",
        "source",
    ]
    writer = csv.DictWriter(output, fieldnames=fields)
    writer.writeheader()
    for feature in features:
        parts = feature.get("parts") or []
        writer.writerow(
            {
                "feature_id": feature.get("feature_id", ""),
                "label": feature.get("label", ""),
                "type": feature.get("type", ""),
                "category": feature.get("category", ""),
                "start_1b": int(feature.get("start", 0)) + 1,
                "end_1b_inclusive": int(feature.get("end", 0)),
                "strand": feature.get("strand", ""),
                "color": feature.get("color", ""),
                "compound": bool(feature.get("is_compound") or len(parts) > 1),
                "operator": feature.get("operator") or "",
                "parts_0b_half_open": json.dumps(parts, sort_keys=True),
                "qualifiers_json": json.dumps(feature.get("qualifiers") or {}, sort_keys=True),
                "source": feature.get("source", ""),
            }
        )
    return output.getvalue()


def map_svg(
    document: SequenceDocument,
    features: Iterable[dict],
    *,
    topology: str,
    title: str | None = None,
) -> str:
    safe_title = str(title or document.name or "Sequence map")
    if str(topology).lower() == "circular":
        return plasmid_svg(
            document.length,
            features=list(features),
            title=safe_title,
            size=620,
            width=760,
            height=620,
        )
    return linear_map_svg(document.length, features=list(features), title=safe_title)


def _load_font(size: int):
    for name in ("DejaVuSans.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(name, size=size)
        except OSError:
            continue
    return ImageFont.load_default()


def _linear_map_raster(
    document: SequenceDocument,
    features: Iterable[dict],
    title: str,
    dpi: int,
) -> bytes:
    dpi = 600 if int(dpi) >= 600 else 300
    scale = dpi / 100.0
    width, height = int(1100 * scale), int(300 * scale)
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    x0, x1, y = 65 * scale, 1035 * scale, 145 * scale
    draw.line((x0, y, x1, y), fill="#64748B", width=max(3, int(4 * scale)))
    title_font = _load_font(max(18, int(18 * scale)))
    label_font = _load_font(max(9, int(9 * scale)))
    tick_font = _load_font(max(9, int(9 * scale)))
    draw.text((width / 2, 25 * scale), title, fill="#20252B", font=title_font, anchor="mm")
    length = max(1, document.length)
    bp_scale = (x1 - x0) / length
    for index, feature in enumerate(features):
        colour = str(feature.get("color") or CATEGORY_COLORS.get(_infer_category(feature), "#657786"))
        strand = feature.get("strand")
        for part in _feature_parts(feature, document.length):
            start_x = x0 + part["start"] * bp_scale
            end_x = x0 + part["end"] * bp_scale
            lane_y = y - 22 * scale if strand != -1 else y + 22 * scale
            draw.line(
                (start_x, lane_y, end_x, lane_y),
                fill=colour,
                width=max(5, int(11 * scale)),
            )
        label_x = x0 + ((int(feature.get("start", 0)) + int(feature.get("end", 0))) / 2) * bp_scale
        label_y = (82 if index % 2 == 0 else 225) * scale
        label = str(feature.get("label") or feature.get("type") or "feature")[:32]
        draw.text((label_x, label_y), label, fill="#263238", font=label_font, anchor="mm")
    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + (x1 - x0) * fraction
        draw.line((x, y - 8 * scale, x, y + 8 * scale), fill="#64748B", width=max(1, int(scale)))
        draw.text(
            (x, 275 * scale),
            f"{round(document.length * fraction):,} bp",
            fill="#64748B",
            font=tick_font,
            anchor="mm",
        )
    output = io.BytesIO()
    image.save(output, format="PNG", dpi=(dpi, dpi), optimize=True)
    return output.getvalue()


def map_png(
    document: SequenceDocument,
    features: Iterable[dict],
    *,
    topology: str,
    dpi: int,
    title: str | None = None,
) -> bytes:
    safe_title = str(title or document.name or "Sequence map")
    if str(topology).lower() == "circular":
        return plasmid_raster(
            document.length,
            features=list(features),
            title=safe_title,
            width=760,
            height=620,
            dpi=dpi,
            fmt="PNG",
        )
    return linear_map_raster(
        document.length,
        features=list(features),
        title=safe_title,
        width=1100,
        height=300,
        dpi=dpi,
    )


def envelope_json(envelope: ResultEnvelope) -> str:
    return json.dumps(envelope.to_dict(), indent=2, sort_keys=True) + "\n"


def feature_editor_rows(features: list[dict]) -> list[dict]:
    """The feature table as the tools show it for editing, web and app alike."""
    return [
        {
            "feature_id": feature["feature_id"],
            "Name": feature["label"],
            "Type": feature["type"],
            "Category": feature["category"],
            "Start (1-based)": int(feature["start"]) + 1,
            "End (1-based inclusive)": int(feature["end"]),
            "Direction": int(feature.get("strand") or 0),
            "Color": feature["color"],
            "Compound": bool(feature.get("is_compound")),
        }
        for feature in features
    ]


def edits_from_editor_rows(rows: list[dict]) -> list[dict]:
    """Turn edited table rows back into the edits apply_feature_edits expects."""
    return [
        {
            "feature_id": row["feature_id"],
            "label": row["Name"],
            "category": row["Category"],
            "start_0b": int(row["Start (1-based)"]) - 1,
            "end_0b": int(row["End (1-based inclusive)"]),
            "strand": int(row["Direction"]) or None,
            "color": row["Color"],
        }
        for row in rows
    ]
