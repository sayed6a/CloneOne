"""Evidence-labelled restriction-site mapping and in-silico digestion.

Coordinates are stored as zero-based slice boundaries.  User-facing rows add
one-based recognition-site and cut-boundary labels explicitly; a cut boundary
is displayed as ``after base N`` rather than being misrepresented as a base.
"""

from __future__ import annotations

import csv
import html
import io
import json
import math
from collections import defaultdict
from collections.abc import Iterable
from itertools import pairwise

import Bio

from cloneone.core.contracts import (
    EvidenceKind,
    EvidenceRecord,
    MoleculeType,
    ReferenceRecord,
    ResultEnvelope,
    SequenceDocument,
)
from cloneone.legacy.enzyme_data import ENZYMES
from cloneone.legacy.restriction_tools import cut_positions, recognition_hits, restriction_sites

POPULAR_ENZYMES = tuple(
    name
    for name in (
        "EcoRI",
        "BamHI",
        "HindIII",
        "XhoI",
        "NotI",
        "NcoI",
        "NdeI",
        "PstI",
        "SalI",
        "KpnI",
        "SpeI",
        "XbaI",
        "BglII",
        "SacI",
        "SmaI",
        "BsaI",
        "BsmBI",
        "MboI",
        "DpnI",
        "HaeIII",
    )
    if name in ENZYMES
)

REBASE_URL = "https://rebase.neb.com/rebase/rebase.html"
BIOPYTHON_RESTRICTION_URL = "https://biopython.org/docs/latest/api/Bio.Restriction.html"


def _validate_document(document: SequenceDocument) -> None:
    if not isinstance(document, SequenceDocument):
        raise TypeError("Find Restriction Sites & Map requires a SequenceDocument.")
    if document.molecule_type is not MoleculeType.DNA:
        raise ValueError("Find Restriction Sites & Map accepts DNA input only.")
    if not document.is_valid:
        raise ValueError("The DNA input contains validation errors.")
    if not document.sequence:
        raise ValueError("The DNA sequence is empty.")


def _normalise_names(enzyme_names: Iterable[str]) -> list[str]:
    names: list[str] = []
    for raw_name in enzyme_names:
        name = str(raw_name or "").strip()
        if not name or name in names:
            continue
        if name not in ENZYMES:
            raise ValueError(f"Unknown commercial restriction enzyme: {name}")
        names.append(name)
    if not names:
        raise ValueError("Select at least one restriction enzyme.")
    return names


def _methylation_warning(enzyme: object) -> str:
    try:
        may_be_affected = bool(enzyme.is_methylable())
    except (AttributeError, TypeError):  # pragma: no cover - future registry compatibility.
        may_be_affected = False
    if not may_be_affected:
        return "No methylation flag is supplied by this bundled registry entry."
    return (
        "Methylation may affect cleavage. Verify the substrate, methylation state and current "
        "REBASE/vendor guidance before physical digestion."
    )


def _activity_warning(enzyme: object) -> str:
    optimum = getattr(enzyme, "opt_temp", None)
    inactivation = getattr(enzyme, "inact_temp", None)
    temperature = f" Registry optimum: {optimum} °C." if optimum is not None else ""
    heat = f" Reported inactivation: {inactivation} °C." if inactivation is not None else ""
    return (
        "In-silico site detection does not establish buffer compatibility, star activity or "
        f"experimental cleavage efficiency.{temperature}{heat} Check the current supplier protocol."
    )


def enzyme_catalog_rows(enzyme_names: Iterable[str] | None = None) -> list[dict]:
    """Return searchable registry metadata without scanning sequence content."""
    names = list(ENZYMES) if enzyme_names is None else _normalise_names(enzyme_names)
    rows = []
    for name in names:
        meta = ENZYMES[name]
        enzyme = meta["enzyme"]
        rows.append(
            {
                "enzyme": name,
                "recognition_site": meta["site"],
                "cut_pattern": meta["elucidate"],
                "end_type": meta["end_type"],
                "overhang": meta["overhang"]
                or ("blunt" if meta["end_type"] == "blunt" else "sequence-dependent"),
                "commercial": bool(meta.get("commercial", True)),
                "supplier_codes": list(meta.get("suppliers") or ()),
                "methylation_warning": _methylation_warning(enzyme),
                "activity_warning": _activity_warning(enzyme),
                "source": "Biopython commercial enzyme registry generated from REBASE data",
                "reference_url": str(getattr(enzyme, "uri", "") or REBASE_URL),
            }
        )
    return rows


def scan_restriction_sites(
    document: SequenceDocument,
    enzyme_names: Iterable[str],
    *,
    topology: str | None = None,
) -> ResultEnvelope:
    """Scan selected commercial enzymes and retain cutters and non-cutters."""
    _validate_document(document)
    names = _normalise_names(enzyme_names)
    resolved_topology = str(topology or document.topology or "linear").lower()
    if resolved_topology not in {"linear", "circular"}:
        raise ValueError("Topology must be linear or circular.")
    circular = resolved_topology == "circular"
    sequence_length = document.length
    enzyme_rows: list[dict] = []
    site_rows: list[dict] = []

    for catalog in enzyme_catalog_rows(names):
        name = catalog["enzyme"]
        cuts = cut_positions(document.sequence, name, circular=circular)
        starts = restriction_sites(document.sequence, name, circular=circular)
        if circular:
            cuts = [position % sequence_length for position in cuts]
        else:
            cuts = [position for position in cuts if 0 <= position <= sequence_length]
        count = len(cuts)
        cutting_class = "non-cutter" if count == 0 else ("unique cutter" if count == 1 else "multiple cutter")
        row = {
            **catalog,
            "count": count,
            "cutting_class": cutting_class,
            "recognition_starts_0b": starts,
            "recognition_positions_1b": [position + 1 for position in starts],
            "cut_boundaries_0b": cuts,
            "cut_boundary_labels": [f"after base {position}" for position in cuts],
        }
        enzyme_rows.append(row)
        for occurrence, hit in enumerate(recognition_hits(document.sequence,name,circular),start=1):
            for cut_pair in hit['cuts'] or [{'top':None,'bottom':None,'supported':False}]:
                start,cut=hit['start'],cut_pair['top']
                site_rows.append({
                    "enzyme":name,"occurrence":occurrence,"recognition_start_0b":start,
                    "recognition_start_1b":start+1,"recognition_end_0b":hit['end'],"strand":hit['strand'],
                    "cut_boundary_0b":cut,"cut_bottom_0b":cut_pair['bottom'],
                    "cleavage_supported":bool(cut_pair['supported']),
                    "cleavage_status":"supported geometry" if cut_pair['supported'] else "insufficient flanks / unsupported",
                    "cut_boundary":f"after base {cut}" if cut_pair['supported'] else "not supported by flanks",
                    "recognition_site":catalog['recognition_site'],"cut_pattern":catalog['cut_pattern'],
                    "end_type":catalog['end_type'],"overhang":cut_pair.get('overhang_top_sequence') or catalog['overhang'],
                    "reference_url":catalog['reference_url'],"wraps_origin":hit['wraps_origin'],
                })

    site_rows.sort(key=lambda row: (row["recognition_start_0b"], row["enzyme"]))
    counts = {
        "all": len(enzyme_rows),
        "unique": sum(row["count"] == 1 for row in enzyme_rows),
        "multiple": sum(row["count"] > 1 for row in enzyme_rows),
        "non_cutters": sum(row["count"] == 0 for row in enzyme_rows),
        "sites": len(site_rows),
    }
    return ResultEnvelope(
        tool_id="restriction_mapper",
        method_version="2.14.1",
        input_ids=[document.record_id],
        settings={"topology": resolved_topology, "enzymes": names},
        results={
            "sequence_name": document.name,
            "sequence_length": sequence_length,
            "topology": resolved_topology,
            "enzyme_rows": enzyme_rows,
            "site_rows": site_rows,
            "counts": counts,
        },
        warnings=[
            "Recognition-site presence is a sequence calculation, not proof of experimental cleavage.",
            "Methylation, buffer, incubation, star activity and supplier conditions require current experimental verification.",
        ],
        evidence=[
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Recognition sites and cut boundaries were calculated directly from the input sequence.",
                method="Bio.Restriction search with explicit linear/circular topology",
                source_id="biopython-restriction",
            ),
            EvidenceRecord(
                kind=EvidenceKind.DATABASE_ANNOTATION,
                statement="Recognition patterns and enzyme metadata come from Biopython's REBASE-derived registry.",
                method=f"Biopython {Bio.__version__} CommOnly registry",
                source_id="rebase",
                limitations="Commercial availability and reaction conditions can change; verify current vendor documentation.",
            ),
        ],
        references=[
            ReferenceRecord(
                source_id="rebase",
                title="REBASE — The Restriction Enzyme Database",
                url=REBASE_URL,
            ),
            ReferenceRecord(
                source_id="biopython-restriction",
                title="Biopython Restriction analysis API",
                url=BIOPYTHON_RESTRICTION_URL,
            ),
        ],
        export_targets=["CSV", "PNG"],
        handoff_targets=[],
    )


def filter_enzyme_rows(
    rows: Iterable[dict],
    *,
    cutting_classes: Iterable[str] = (),
    end_types: Iterable[str] = (),
    commercial_only: bool = False,
) -> list[dict]:
    """Apply explicit result filters without rerunning the scientific scan."""
    class_filter = {str(value).lower() for value in cutting_classes}
    end_filter = {str(value).lower() for value in end_types}
    return [
        row
        for row in rows
        if (not class_filter or str(row.get("cutting_class", "")).lower() in class_filter)
        and (not end_filter or str(row.get("end_type", "")).lower() in end_filter)
        and (not commercial_only or bool(row.get("commercial")))
    ]


def _terminal(boundary: int | None, boundary_enzymes: dict[int, list[dict]], physical: str) -> dict:
    if boundary is None:
        return {"kind": "physical_end", "label": physical, "enzymes": []}
    entries = boundary_enzymes.get(boundary, [])
    return {
        "kind": "restriction_cut" if entries else "physical_end",
        "label": ", ".join(item["enzyme"] for item in entries) if entries else physical,
        "enzymes": entries,
    }


def digest_sequence(
    document: SequenceDocument,
    enzyme_names: Iterable[str],
    *,
    topology: str | None = None,
) -> ResultEnvelope:
    """Return conserved physical fragments for a single or multiple digest."""
    scan = scan_restriction_sites(document, enzyme_names, topology=topology)
    resolved_topology = scan.results["topology"]
    circular = resolved_topology == "circular"
    sequence = document.sequence
    length = len(sequence)
    boundary_enzymes: dict[int, list[dict]] = defaultdict(list)
    for site in scan.results["site_rows"]:
        # A site whose cleavage the scan could not support (its cut boundary falls
        # outside this linear molecule) does not cut, so it cannot split a fragment.
        if not site.get("cleavage_supported") or site["cut_boundary_0b"] is None:
            continue
        boundary = int(site["cut_boundary_0b"])
        boundary_enzymes[boundary].append(
            {
                "enzyme": site["enzyme"],
                "end_type": site["end_type"],
                "overhang": site["overhang"],
            }
        )
    cuts = sorted(boundary_enzymes)
    fragments: list[dict] = []

    if not cuts:
        fragments.append(
            {
                "fragment_id": "fragment_1",
                "start_0b": 0,
                "end_0b": length,
                "display_interval": f"1–{length}" if length else "empty",
                "length": length,
                "sequence": sequence,
                "wraps_origin": False,
                "left_terminal": _terminal(None, boundary_enzymes, "sequence start"),
                "right_terminal": _terminal(None, boundary_enzymes, "sequence end"),
            }
        )
    elif not circular:
        boundaries = [0, *[cut for cut in cuts if 0 < cut < length], length]
        boundaries = sorted(set(boundaries))
        for index, (start, end) in enumerate(pairwise(boundaries), start=1):
            if end <= start:
                continue
            fragments.append(
                {
                    "fragment_id": f"fragment_{index}",
                    "start_0b": start,
                    "end_0b": end,
                    "display_interval": f"{start + 1}–{end}",
                    "length": end - start,
                    "sequence": sequence[start:end],
                    "wraps_origin": False,
                    "left_terminal": _terminal(
                        start if start in boundary_enzymes else None,
                        boundary_enzymes,
                        "sequence start",
                    ),
                    "right_terminal": _terminal(
                        end if end in boundary_enzymes else None,
                        boundary_enzymes,
                        "sequence end",
                    ),
                }
            )
    else:
        circular_cuts = sorted({cut % length for cut in cuts})
        for index, start in enumerate(circular_cuts, start=1):
            end = circular_cuts[index % len(circular_cuts)]
            wraps = end <= start
            fragment_sequence = sequence[start:] + sequence[:end] if wraps else sequence[start:end]
            interval = f"{start + 1}–{length}; 1–{end}" if wraps else f"{start + 1}–{end}"
            fragments.append(
                {
                    "fragment_id": f"fragment_{index}",
                    "start_0b": start,
                    "end_0b": end,
                    "display_interval": interval,
                    "length": len(fragment_sequence),
                    "sequence": fragment_sequence,
                    "wraps_origin": wraps,
                    "left_terminal": _terminal(start, boundary_enzymes, ""),
                    "right_terminal": _terminal(end, boundary_enzymes, ""),
                }
            )

    total_fragment_length = sum(fragment["length"] for fragment in fragments)
    conserved = total_fragment_length == length
    if not conserved:  # pragma: no cover - invariant guard.
        raise RuntimeError(
            f"Digest fragment conservation failed: {total_fragment_length} != {length}."
        )
    reconstructed = "".join(fragment["sequence"] for fragment in fragments)
    if circular and cuts:
        origin = fragments[0]["start_0b"]
        expected = sequence[origin:] + sequence[:origin]
    else:
        origin = 0
        expected = sequence
    reconstructed_exactly = reconstructed == expected
    if not reconstructed_exactly:  # pragma: no cover - invariant guard.
        raise RuntimeError("Digest fragment reconstruction failed.")

    return ResultEnvelope(
        tool_id="restriction_digest",
        method_version="2.14.1",
        input_ids=[document.record_id],
        settings=scan.settings,
        results={
            "sequence_name": document.name,
            "sequence_length": length,
            "topology": resolved_topology,
            "cuts": [
                {"boundary_0b": boundary, "after_base": boundary, "enzymes": enzymes}
                for boundary, enzymes in sorted(boundary_enzymes.items())
            ],
            "fragments": fragments,
            "fragment_count": len(fragments),
            "total_fragment_length": total_fragment_length,
            "length_conserved": conserved,
            "reconstruction_origin_0b": origin,
            "reconstructed_exactly": reconstructed_exactly,
        },
        warnings=list(scan.warnings),
        evidence=list(scan.evidence)
        + [
            EvidenceRecord(
                kind=EvidenceKind.DIRECT_CALCULATION,
                statement="Fragment boundaries, sequences and terminal-end labels were calculated from the selected cut boundaries.",
                method="Deterministic linear/circular slice reconstruction with length conservation",
            )
        ],
        references=list(scan.references),
        export_targets=["CSV"],
        handoff_targets=[],
    )


def enzyme_rows_csv(rows: Iterable[dict]) -> str:
    output = io.StringIO()
    fields = [
        "enzyme",
        "recognition_site",
        "cut_pattern",
        "count",
        "cutting_class",
        "recognition_positions_1b",
        "cut_boundary_labels",
        "end_type",
        "overhang",
        "commercial",
        "methylation_warning",
        "activity_warning",
        "reference_url",
    ]
    writer = csv.DictWriter(output, fieldnames=fields, extrasaction="ignore")
    writer.writeheader()
    for row in rows:
        record = dict(row)
        for key in ("recognition_positions_1b", "cut_boundary_labels"):
            record[key] = "; ".join(str(item) for item in record.get(key, []))
        writer.writerow(record)
    return output.getvalue()


def fragment_rows_csv(fragments: Iterable[dict]) -> str:
    output = io.StringIO()
    fields = [
        "fragment_id",
        "display_interval",
        "length",
        "wraps_origin",
        "left_end",
        "right_end",
        "sequence",
    ]
    writer = csv.DictWriter(output, fieldnames=fields)
    writer.writeheader()
    for fragment in fragments:
        writer.writerow(
            {
                "fragment_id": fragment["fragment_id"],
                "display_interval": fragment["display_interval"],
                "length": fragment["length"],
                "wraps_origin": fragment["wraps_origin"],
                "left_end": fragment["left_terminal"]["label"],
                "right_end": fragment["right_terminal"]["label"],
                "sequence": fragment["sequence"],
            }
        )
    return output.getvalue()


def fragments_fasta(name: str, fragments: Iterable[dict]) -> str:
    lines: list[str] = []
    safe_name = str(name or "sequence").replace(" ", "_")
    for fragment in fragments:
        lines.append(
            f">{safe_name}_{fragment['fragment_id']} interval={fragment['display_interval']} "
            f"length={fragment['length']}"
        )
        sequence = fragment["sequence"]
        lines.extend(sequence[index : index + 80] for index in range(0, len(sequence), 80))
    return "\n".join(lines) + "\n"


def envelope_json(envelope: ResultEnvelope) -> str:
    return json.dumps(envelope.to_dict(), indent=2, sort_keys=True) + "\n"


def restriction_map_svg(
    sequence_length: int,
    site_rows: Iterable[dict],
    *,
    topology: str,
    title: str,
    selected_enzymes: Iterable[str] = (),
) -> str:
    """Render every calculated site with collision-aware, uncapped labels."""
    length = max(1, int(sequence_length))
    sites = sorted(
        site_rows,
        key=lambda row: (int(row.get("cut_boundary_0b", 0)), str(row.get("enzyme", ""))),
    )
    selected = set(selected_enzymes)
    safe_title = html.escape(str(title or "Restriction map"))

    def distribute(entries: list[dict], top: float, bottom: float) -> None:
        for side in ("left", "right"):
            group = sorted(
                (entry for entry in entries if entry["side"] == side),
                key=lambda entry: entry["desired_y"],
            )
            if not group:
                continue
            gap = min(18.0, (bottom - top) / max(1, len(group) - 1))
            positions: list[float] = []
            for entry in group:
                label_y = max(top, min(bottom, entry["desired_y"]))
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
            for entry, label_y in zip(group, positions, strict=True):
                entry["label_y"] = label_y

    if str(topology).lower() == "circular":
        radius = 175
        preliminary = []
        side_counts = {"left": 0, "right": 0}
        longest_label = 0
        for site in sites:
            boundary = int(site["cut_boundary_0b"]) % length
            angle = 2 * math.pi * boundary / length - math.pi / 2
            label = f"{site['enzyme']} · {site['cut_boundary']}"
            side = "right" if math.cos(angle) >= 0 else "left"
            side_counts[side] += 1
            longest_label = max(longest_label, len(label))
            preliminary.append(
                {
                    "site": site,
                    "angle": angle,
                    "label": label,
                    "side": side,
                }
            )
        label_room = max(110.0, longest_label * 6.2)
        width = max(760, int(2 * (radius + 92 + label_room)))
        height = max(620, int(72 + max(side_counts.values(), default=0) * 18))
        cx, cy = width / 2, height / 2
        for entry in preliminary:
            entry["desired_y"] = cy + (radius + 46) * math.sin(entry["angle"])
        distribute(preliminary, 28, height - 28)
        output = [
            (
                f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
                f'role="img" aria-label="Circular restriction map" data-site-count="{len(sites)}">'
            ),
            '<rect width="100%" height="100%" fill="#FCFDFA"/>',
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius}" fill="none" stroke="#26363D" stroke-width="4"/>',
        ]
        for entry in preliminary:
            site = entry["site"]
            angle = entry["angle"]
            x1 = cx + (radius - 9) * math.cos(angle)
            y1 = cy + (radius - 9) * math.sin(angle)
            x2 = cx + (radius + 18) * math.cos(angle)
            y2 = cy + (radius + 18) * math.sin(angle)
            colour = "#5F8192" if site["enzyme"] in selected else "#69767C"
            elbow_x = cx + radius + 54 if entry["side"] == "right" else cx - radius - 54
            label_x = cx + radius + 74 if entry["side"] == "right" else cx - radius - 74
            line_end = label_x - 7 if entry["side"] == "right" else label_x + 7
            anchor = "start" if entry["side"] == "right" else "end"
            output.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{colour}" stroke-width="3"/>'
            )
            output.append(
                f'<polyline points="{x2:.1f},{y2:.1f} {elbow_x:.1f},{entry["label_y"]:.1f} '
                f'{line_end:.1f},{entry["label_y"]:.1f}" fill="none" stroke="{colour}" '
                f'stroke-width="1.2" data-kind="restriction-site-leader"/>'
            )
            output.append(
                f'<text x="{label_x:.1f}" y="{entry["label_y"]:.1f}" text-anchor="{anchor}" '
                f'dominant-baseline="middle" font-family="Arial,sans-serif" font-size="10" '
                f'fill="#38464B" data-kind="restriction-site-label">'
                f'{html.escape(entry["label"])}</text>'
            )
        output.extend(
            [
                f'<text x="{cx}" y="{cy - 5}" text-anchor="middle" font-family="Arial" font-size="18" font-weight="700">{safe_title}</text>',
                f'<text x="{cx}" y="{cy + 20}" text-anchor="middle" font-family="Arial" font-size="12" fill="#64748B">{length:,} bp · circular</text>',
                "</svg>",
            ]
        )
        return "".join(output)

    width = 1100
    x0, x1 = 65, 1035
    scale = (x1 - x0) / length
    labels = []
    lane_rights: list[float] = []
    for site in sites:
        site_x = x0 + int(site["cut_boundary_0b"]) * scale
        label = f"{site['enzyme']} · {site['cut_boundary']}"
        half_width = max(24.0, len(label) * 3.1)
        label_x = max(half_width + 8, min(width - half_width - 8, site_x))
        lane = 0
        while lane < len(lane_rights) and label_x - half_width <= lane_rights[lane] + 8:
            lane += 1
        if lane == len(lane_rights):
            lane_rights.append(label_x + half_width)
        else:
            lane_rights[lane] = label_x + half_width
        labels.append(
            {
                "site": site,
                "site_x": site_x,
                "label_x": label_x,
                "label": label,
                "lane": lane,
            }
        )
    height = max(250, 175 + max(1, len(lane_rights)) * 18)
    y = height - 72
    output = [
        (
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
            f'role="img" aria-label="Linear restriction map" data-site-count="{len(sites)}">'
        ),
        '<rect width="100%" height="100%" fill="#FCFDFA"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18" font-weight="700">{safe_title}</text>',
        f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" stroke="#26363D" stroke-width="5"/>',
    ]
    for entry in labels:
        site = entry["site"]
        colour = "#5F8192" if site["enzyme"] in selected else "#69767C"
        label_y = 56 + entry["lane"] * 18
        output.append(
            f'<line x1="{entry["site_x"]:.1f}" y1="{y - 15}" x2="{entry["site_x"]:.1f}" '
            f'y2="{y + 15}" stroke="{colour}" stroke-width="3"/>'
        )
        output.append(
            f'<polyline points="{entry["site_x"]:.1f},{y - 15:.1f} '
            f'{entry["site_x"]:.1f},{label_y + 7:.1f} {entry["label_x"]:.1f},{label_y + 7:.1f}" '
            f'fill="none" stroke="{colour}" stroke-width="1" data-kind="restriction-site-leader"/>'
        )
        output.append(
            f'<text x="{entry["label_x"]:.1f}" y="{label_y:.1f}" text-anchor="middle" '
            f'font-family="Arial,sans-serif" font-size="10" fill="#38464B" '
            f'data-kind="restriction-site-label">{html.escape(entry["label"])}</text>'
        )
    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + (x1 - x0) * fraction
        base = round(length * fraction)
        output.append(
            f'<text x="{x:.1f}" y="{height - 12}" text-anchor="middle" font-family="Arial" '
            f'font-size="10" fill="#64748B">{base:,} bp</text>'
        )
    output.append("</svg>")
    return "".join(output)


def _restriction_tick_values(sequence_length: int, *, target_intervals: int = 6) -> tuple[int, ...]:
    """Return readable whole-sequence ticks using a 1/2/5 decimal step."""
    length = max(1, int(sequence_length))
    raw_step = length / max(1, int(target_intervals))
    magnitude = 10 ** math.floor(math.log10(max(1.0, raw_step)))
    step = next(
        int(magnitude * multiplier)
        for multiplier in (1, 2, 5, 10)
        if magnitude * multiplier >= raw_step
    )
    values = list(range(0, length + 1, max(1, step)))
    if values[-1] != length:
        values.append(length)
    return tuple(values)


def restriction_map_display_settings(
    sequence_length: int,
    site_rows: Iterable[dict],
    *,
    title: str,
) -> dict[str, object]:
    """Resolve bounded map typography from title length and label density.

    Sequence length changes coordinate precision and tick spacing, but never
    directly shrinks the restriction-site text. Site density and unusually
    long labels can reduce that text within a deliberately narrow readable
    range; collision lanes then provide the remaining separation.
    """
    length = max(1, int(sequence_length))
    sites = list(site_rows)
    labels = [
        f"{site.get('enzyme', 'site')} · {site.get('cut_boundary', 'cut')}"
        for site in sites
    ]
    longest_label = max((len(label) for label in labels), default=0)
    site_count = len(sites)
    if site_count <= 12:
        label_size = 26
    elif site_count <= 30:
        label_size = 24
    elif site_count <= 60:
        label_size = 22
    elif site_count <= 100:
        label_size = 20
    else:
        label_size = 18
    if longest_label > 36:
        label_size -= 2
    label_size = max(18, min(26, label_size))

    title_text = str(title or "Restriction map")
    estimated_fit = int(1900 / max(1.0, len(title_text) * 0.58))
    title_size = max(24, min(38, estimated_fit))
    ticks = _restriction_tick_values(length)
    longest_tick = max(len(f"{tick:,} bp") for tick in ticks)
    tick_size = 18 if longest_tick > 12 else 20
    return {
        "title_font_px": title_size,
        "label_font_px": label_size,
        "tick_font_px": tick_size,
        "subtitle_font_px": 19,
        "lane_gap_px": max(36, label_size + 14),
        "tick_values": ticks,
        "site_count": site_count,
        "longest_label_characters": longest_label,
    }


def restriction_map_png(
    sequence_length: int,
    site_rows: Iterable[dict],
    *,
    topology: str,
    title: str,
    dpi: int = 600,
) -> bytes:
    """Render the complete restriction map as a collision-free PNG.

    Linear maps use measured horizontal lanes. Circular maps distribute labels
    into left and right columns. Both layouts preserve a bounded readable type
    scale while expanding the canvas when label density requires more room.
    """
    from PIL import Image, ImageDraw, ImageFont

    length = max(1, int(sequence_length))
    sites = sorted(
        site_rows,
        key=lambda row: (int(row.get("cut_boundary_0b", 0)), str(row.get("enzyme", ""))),
    )
    output_dpi = max(72, int(dpi or 600))
    display = restriction_map_display_settings(length, sites, title=title)

    def font(size: int):
        for path in (
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
            "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
        ):
            try:
                return ImageFont.truetype(path, size)
            except OSError:
                continue
        return ImageFont.load_default()

    title_font = font(int(display["title_font_px"]))
    label_font = font(int(display["label_font_px"]))
    tick_font = font(int(display["tick_font_px"]))
    small_font = font(int(display["subtitle_font_px"]))
    lane_gap = int(display["lane_gap_px"])
    tick_values = tuple(int(value) for value in display["tick_values"])

    if str(topology or "linear").casefold() == "circular":
        width = 2200
        radius = 650
        draw_probe = ImageDraw.Draw(Image.new("RGB", (1, 1)))
        labels: list[dict] = []
        side_counts = {"left": 0, "right": 0}
        for site in sites:
            boundary = int(site.get("cut_boundary_0b", 0)) % length
            angle = (2 * math.pi * boundary / length) - math.pi / 2
            label = f"{site.get('enzyme', 'site')} · {site.get('cut_boundary', 'cut')}"
            bbox = draw_probe.textbbox((0, 0), label, font=label_font)
            side = "right" if math.cos(angle) >= 0 else "left"
            side_counts[side] += 1
            labels.append(
                {
                    "site": site,
                    "angle": angle,
                    "label": label,
                    "side": side,
                    "text_width": bbox[2] - bbox[0],
                }
            )

        # The circle remains a constant size, so sequence length never makes
        # labels visually tiny or huge. Only a dense side grows the canvas.
        busiest_side = max(side_counts.values(), default=0)
        height = max(2200, 250 + busiest_side * lane_gap)
        cx, cy = width // 2, height // 2
        label_top, label_bottom = 150, height - 100
        for item in labels:
            item["desired_y"] = cy + (radius + 65) * math.sin(float(item["angle"]))

        for side in ("left", "right"):
            group = sorted(
                (item for item in labels if item["side"] == side),
                key=lambda item: float(item["desired_y"]),
            )
            positions: list[float] = []
            for item in group:
                label_y = max(label_top, min(label_bottom, float(item["desired_y"])))
                if positions:
                    label_y = max(label_y, positions[-1] + lane_gap)
                positions.append(label_y)
            if positions and positions[-1] > label_bottom:
                overflow = positions[-1] - label_bottom
                positions = [position - overflow for position in positions]
            for index in range(len(positions) - 2, -1, -1):
                positions[index] = min(positions[index], positions[index + 1] - lane_gap)
            if positions and positions[0] < label_top:
                underflow = label_top - positions[0]
                positions = [position + underflow for position in positions]
            for item, label_y in zip(group, positions, strict=True):
                item["label_y"] = label_y

        image = Image.new("RGB", (width, height), "white")
        draw = ImageDraw.Draw(image)
        draw.text((cx, 45), str(title or "Restriction map"), fill="#16324F", font=title_font, anchor="ma")
        draw.text(
            (cx, 92),
            f"{length:,} bp · circular · coordinate scale starts at 0",
            fill="#64748B",
            font=small_font,
            anchor="ma",
        )
        draw.ellipse(
            (cx - radius, cy - radius, cx + radius, cy + radius),
            outline="#64748B",
            width=8,
        )
        draw.line((cx, cy - radius - 18, cx, cy - radius + 18), fill="#16324F", width=4)
        draw.text(
            (cx, cy - radius + 45),
            f"0 / {length:,} bp",
            fill="#64748B",
            font=tick_font,
            anchor="ma",
        )
        draw.text((cx, cy), "circular DNA", fill="#16324F", font=title_font, anchor="mm")

        # Add a readable coordinate scale around the complete circle. The
        # existing 0/length labels remain explicit; these intermediate ticks
        # make site positions followable when circular mode is selected too.
        for tick in tick_values:
            distance_from_origin = min(tick, length - tick) / length
            if tick in {0, length} or distance_from_origin < 0.06:
                continue
            angle = (2 * math.pi * tick / length) - math.pi / 2
            tick_inner = radius - 28
            tick_outer = radius - 8
            x_inner = cx + tick_inner * math.cos(angle)
            y_inner = cy + tick_inner * math.sin(angle)
            x_outer = cx + tick_outer * math.cos(angle)
            y_outer = cy + tick_outer * math.sin(angle)
            draw.line((x_inner, y_inner, x_outer, y_outer), fill="#94A3B8", width=3)
            label_radius = radius - 58
            draw.text(
                (
                    cx + label_radius * math.cos(angle),
                    cy + label_radius * math.sin(angle),
                ),
                f"{tick:,} bp",
                fill="#64748B",
                font=small_font,
                anchor="mm",
            )

        for item in labels:
            site = item["site"]
            angle = float(item["angle"])
            colour = "#0B69C7" if str(site.get("end_type", "")) == "blunt" else "#C23B3B"
            inner = radius - 14
            outer = radius + 24
            x_inner = cx + inner * math.cos(angle)
            y_inner = cy + inner * math.sin(angle)
            x_outer = cx + outer * math.cos(angle)
            y_outer = cy + outer * math.sin(angle)
            is_right = item["side"] == "right"
            label_y = float(item["label_y"])
            text_width = float(item["text_width"])
            text_x = width - 55 if is_right else 55
            elbow_x = cx + radius + 55 if is_right else cx - radius - 55
            line_end_x = text_x - text_width - 10 if is_right else text_x + text_width + 10
            draw.line((x_inner, y_inner, x_outer, y_outer), fill=colour, width=6)
            draw.line(
                (x_outer, y_outer, elbow_x, label_y, line_end_x, label_y),
                fill=colour,
                width=2,
            )
            anchor = "rm" if is_right else "lm"
            draw.text(
                (text_x, label_y),
                item["label"],
                fill="#263238",
                font=label_font,
                anchor=anchor,
            )

        draw.text(
            (100, height - 35),
            "Restriction sites are calculated from the supplied sequence; cleavage conditions require experimental verification.",
            fill="#64748B",
            font=small_font,
            anchor="ls",
        )
        output = io.BytesIO()
        image.save(output, format="PNG", dpi=(output_dpi, output_dpi), optimize=True)
        return output.getvalue()

    width = 2200
    left, right = 100, width - 100
    scale = (right - left) / length

    labels: list[dict] = []
    lane_rights: list[float] = []
    for site in sites:
        x = left + int(site.get("cut_boundary_0b", 0)) * scale
        label = f"{site.get('enzyme', 'site')} · {site.get('cut_boundary', 'cut')}"
        bbox = ImageDraw.Draw(Image.new("RGB", (1, 1))).textbbox((0, 0), label, font=label_font)
        half_width = (bbox[2] - bbox[0]) / 2 + 10
        lane = 0
        while lane < len(lane_rights) and x - half_width <= lane_rights[lane]:
            lane += 1
        if lane == len(lane_rights):
            lane_rights.append(x + half_width)
        else:
            lane_rights[lane] = x + half_width
        labels.append({"site": site, "x": x, "label": label, "lane": lane})

    lane_count = max(1, len(lane_rights))
    height = 250 + lane_count * lane_gap
    baseline = height - 92
    image = Image.new("RGB", (width, height), "white")
    draw = ImageDraw.Draw(image)
    draw.text((width / 2, 28), str(title or "Restriction map"), fill="#16324F", font=title_font, anchor="ma")
    draw.text(
        (width / 2, 68),
        f"{length:,} bp · {str(topology or 'linear').lower()} · coordinate scale starts at 0",
        fill="#64748B",
        font=small_font,
        anchor="ma",
    )
    draw.line((left, baseline, right, baseline), fill="#64748B", width=6)
    draw.line((left, baseline - 12, left, baseline + 12), fill="#16324F", width=3)
    draw.line((right, baseline - 12, right, baseline + 12), fill="#16324F", width=3)

    for tick in tick_values:
        x = left + tick * scale
        draw.line((x, baseline + 2, x, baseline + 18), fill="#64748B", width=2)
        draw.text((x, baseline + 25), f"{tick:,} bp", fill="#64748B", font=tick_font, anchor="ma")

    for item in labels:
        site = item["site"]
        x = item["x"]
        colour = "#0B69C7" if str(site.get("end_type", "")) == "blunt" else "#C23B3B"
        draw.line((x, baseline - 14, x, baseline + 14), fill=colour, width=5)
        label_y = baseline - 28 - item["lane"] * lane_gap
        draw.line((x, baseline - 15, x, label_y + 18), fill=colour, width=2)
        draw.text((x, label_y), item["label"], fill="#263238", font=label_font, anchor="ms")

    draw.text(
        (left, height - 25),
        "Restriction sites are calculated from the supplied sequence; cleavage conditions require experimental verification.",
        fill="#64748B",
        font=small_font,
        anchor="ls",
    )
    output = io.BytesIO()
    image.save(output, format="PNG", dpi=(output_dpi, output_dpi), optimize=True)
    return output.getvalue()


def enzyme_display_rows(rows: list[dict]) -> list[dict]:
    """The enzyme table as the tools show it, web and app alike."""
    return [
        {
            "Enzyme": row["enzyme"],
            "Recognition site": row["recognition_site"],
            "Cut pattern": row["cut_pattern"],
            "Count": row["count"],
            "Class": row["cutting_class"],
            "Cut boundaries": ", ".join(row["cut_boundary_labels"]) or "none",
            "End": row["end_type"],
            "Overhang": row["overhang"],
            "Commercial": row["commercial"],
            "Methylation/activity caution": (
                row["methylation_warning"] + " " + row["activity_warning"]
            ),
            "Reference": row["reference_url"],
        }
        for row in rows
    ]


def fragment_display_rows(fragments: list[dict]) -> list[dict]:
    """The digest fragment table as the tools show it."""
    return [
        {
            "Fragment": fragment["fragment_id"],
            "Coordinates (1-based)": fragment["display_interval"],
            "Length (bp)": fragment["length"],
            "Wraps origin": fragment["wraps_origin"],
            "Left terminal": fragment["left_terminal"]["label"],
            "Right terminal": fragment["right_terminal"]["label"],
            "Sequence": fragment["sequence"],
        }
        for fragment in fragments
    ]


def available_enzymes(end_type: str | None = None, *, popular_only: bool = True) -> tuple[str, ...]:
    """The enzyme names a tool offers: the popular preset or the whole registry.

    ``end_type`` is the registry's own class ("blunt", "5' overhang",
    "3' overhang", "unknown"); None keeps every class.
    """
    names = POPULAR_ENZYMES if popular_only else tuple(ENZYMES)
    if end_type is None:
        return tuple(names)
    return tuple(
        name for name in names if str(ENZYMES[name].get("end_type", "")).lower() == end_type
    )
