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
from enzyme_data import ENZYMES
from restriction_tools import cut_positions, restriction_sites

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
        for occurrence, (start, cut) in enumerate(zip(starts, cuts), start=1):
            site_rows.append(
                {
                    "enzyme": name,
                    "occurrence": occurrence,
                    "recognition_start_0b": start,
                    "recognition_start_1b": start + 1,
                    "cut_boundary_0b": cut,
                    "cut_boundary": f"after base {cut}",
                    "recognition_site": catalog["recognition_site"],
                    "cut_pattern": catalog["cut_pattern"],
                    "end_type": catalog["end_type"],
                    "overhang": catalog["overhang"],
                    "reference_url": catalog["reference_url"],
                }
            )

    site_rows.sort(key=lambda row: (row["cut_boundary_0b"], row["enzyme"]))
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
    """Render a deterministic linear or circular restriction-site overview."""
    length = max(1, int(sequence_length))
    sites = list(site_rows)
    selected = set(selected_enzymes)
    safe_title = html.escape(str(title or "Restriction map"))
    if str(topology).lower() == "circular":
        width = height = 620
        cx = cy = 310
        radius = 175
        output = [
            f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-label="Circular restriction map">',
            '<rect width="100%" height="100%" fill="white"/>',
            f'<circle cx="{cx}" cy="{cy}" r="{radius}" fill="none" stroke="#64748B" stroke-width="4"/>',
        ]
        for index, site in enumerate(sites):
            angle = 2 * math.pi * int(site["cut_boundary_0b"]) / length - math.pi / 2
            x1 = cx + (radius - 9) * math.cos(angle)
            y1 = cy + (radius - 9) * math.sin(angle)
            x2 = cx + (radius + 18) * math.cos(angle)
            y2 = cy + (radius + 18) * math.sin(angle)
            colour = "#0B69C7" if site["enzyme"] in selected else "#D64545"
            output.append(
                f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{colour}" stroke-width="3"/>'
            )
            if index < 36:
                lx = cx + (radius + 42 + 12 * (index % 2)) * math.cos(angle)
                ly = cy + (radius + 42 + 12 * (index % 2)) * math.sin(angle)
                anchor = "start" if lx >= cx else "end"
                output.append(
                    f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" font-family="Arial" font-size="10" fill="#263238">'
                    f'{html.escape(site["enzyme"])} · {site["cut_boundary"]}</text>'
                )
        output.extend(
            [
                f'<text x="{cx}" y="{cy - 5}" text-anchor="middle" font-family="Arial" font-size="18" font-weight="700">{safe_title}</text>',
                f'<text x="{cx}" y="{cy + 20}" text-anchor="middle" font-family="Arial" font-size="12" fill="#64748B">{length:,} bp · circular</text>',
                "</svg>",
            ]
        )
        return "".join(output)

    width, height = 1100, 250
    x0, x1, y = 65, 1035, 120
    scale = (x1 - x0) / length
    output = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" role="img" aria-label="Linear restriction map">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<text x="{width / 2}" y="28" text-anchor="middle" font-family="Arial" font-size="18" font-weight="700">{safe_title}</text>',
        f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" stroke="#64748B" stroke-width="5"/>',
    ]
    for index, site in enumerate(sites):
        x = x0 + int(site["cut_boundary_0b"]) * scale
        colour = "#0B69C7" if site["enzyme"] in selected else "#D64545"
        up = index % 2 == 0
        label_y = 65 if up else 188
        output.append(
            f'<line x1="{x:.1f}" y1="{y - 15}" x2="{x:.1f}" y2="{y + 15}" stroke="{colour}" stroke-width="3"/>'
        )
        if index < 60:
            output.append(
                f'<line x1="{x:.1f}" y1="{y + (-15 if up else 15)}" x2="{x:.1f}" y2="{label_y + (7 if up else -12)}" stroke="{colour}" stroke-width="1"/>'
            )
            output.append(
                f'<text x="{x:.1f}" y="{label_y}" text-anchor="middle" font-family="Arial" font-size="10" fill="#263238">'
                f'{html.escape(site["enzyme"])} · {site["cut_boundary"]}</text>'
            )
    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = x0 + (x1 - x0) * fraction
        base = round(length * fraction)
        output.append(
            f'<text x="{x:.1f}" y="238" text-anchor="middle" font-family="Arial" font-size="10" fill="#64748B">{base:,} bp</text>'
        )
    output.append("</svg>")
    return "".join(output)


def restriction_map_png(
    sequence_length: int,
    site_rows: Iterable[dict],
    *,
    topology: str,
    title: str,
) -> bytes:
    """Render the complete restriction map as a collision-free PNG.

    The PNG is deliberately a full-length linear reading guide even for a
    circular input: the topology is stated in the title and the origin-to-end
    coordinate scale remains easy to follow.  Label lanes are assigned from
    measured text widths so closely spaced sites never overwrite one another.
    """
    from PIL import Image, ImageDraw, ImageFont

    length = max(1, int(sequence_length))
    sites = sorted(
        list(site_rows),
        key=lambda row: (int(row.get("cut_boundary_0b", 0)), str(row.get("enzyme", ""))),
    )
    width = 2200
    left, right = 100, width - 100
    scale = (right - left) / length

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

    title_font = font(30)
    label_font = font(17)
    tick_font = font(16)
    small_font = font(15)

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
    height = 240 + lane_count * 34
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

    tick_step = 500 if length <= 10_000 else 1_000
    ticks = list(range(0, length + 1, tick_step))
    if ticks[-1] != length:
        ticks.append(length)
    for tick in ticks:
        x = left + tick * scale
        draw.line((x, baseline + 2, x, baseline + 18), fill="#64748B", width=2)
        draw.text((x, baseline + 25), f"{tick:,} bp", fill="#64748B", font=tick_font, anchor="ma")

    for item in labels:
        site = item["site"]
        x = item["x"]
        colour = "#0B69C7" if str(site.get("end_type", "")) == "blunt" else "#C23B3B"
        draw.line((x, baseline - 14, x, baseline + 14), fill=colour, width=5)
        label_y = baseline - 25 - item["lane"] * 34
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
    image.save(output, format="PNG", optimize=True)
    return output.getvalue()
