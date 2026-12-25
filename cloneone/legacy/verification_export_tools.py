from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass
from io import BytesIO, StringIO
from zipfile import ZIP_DEFLATED, ZipFile

from Bio.Seq import Seq
from PIL import Image, ImageDraw, ImageFont
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.lib.utils import ImageReader
from reportlab.pdfgen import canvas
from reportlab.platypus import (
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from cloneone import __version__
from cloneone.legacy.alignment_tools import ComparisonResult, compare_sequences


@dataclass
class ReferenceRegions:
    goi_name: str
    goi_start: int | None
    goi_end: int | None
    source: str

    @property
    def has_goi(self) -> bool:
        return (
            self.goi_start is not None
            and self.goi_end is not None
            and self.goi_end > self.goi_start
        )


def _feature_label(feature: dict) -> str:
    label = str(feature.get("label") or "").strip()
    if label:
        return label
    q = feature.get("qualifiers") or {}
    for key in ("gene", "label", "name", "locus_tag", "product"):
        vals = q.get(key) or []
        if not isinstance(vals, (list, tuple)):
            vals = [vals]
        for value in vals:
            text = str(value or "").strip()
            if text:
                return text
    return ""


def identify_reference_regions(
    sequence: str,
    features: list[dict] | None = None,
    metadata: dict | None = None,
    left_junction: int | None = None,
    right_junction: int | None = None,
) -> ReferenceRegions:
    """Identify GOI boundaries from the finalized CloneOne reference metadata.

    Ligation junctions are authoritative when present. If the reference came
    from an annotated upload, the GOI name in metadata is matched against
    feature labels/qualifiers. No coordinates are guessed when neither source
    is available.
    """
    seq_len = len(sequence or "")
    metadata = metadata or {}
    goi_name = str(metadata.get("goi_name") or metadata.get("insert_name") or "GOI").strip() or "GOI"

    if left_junction is not None and right_junction is not None:
        start = max(0, min(seq_len, int(left_junction)))
        end = max(0, min(seq_len, int(right_junction)))
        if end > start:
            return ReferenceRegions(goi_name, start, end, "CloneOne ligation junctions")

    wanted = goi_name.lower()
    candidates = []
    for feature in features or []:
        label = _feature_label(feature)
        if not label:
            continue
        score = 0
        ll = label.lower()
        if wanted and wanted != "goi" and wanted == ll:
            score = 3
        elif wanted and wanted != "goi" and wanted in ll:
            score = 2
        elif str(feature.get("type") or "").lower() in {"cds", "gene"} and ll not in {"", "unknown"}:
            score = 1
        if score:
            start = max(0, min(seq_len, int(feature.get("start", 0) or 0)))
            end = max(0, min(seq_len, int(feature.get("end", 0) or 0)))
            if end > start:
                candidates.append((score, end - start, label, start, end))
    if candidates:
        candidates.sort(reverse=True)
        _, _, label, start, end = candidates[0]
        return ReferenceRegions(goi_name if goi_name != "GOI" else label, start, end, "source annotation metadata")

    return ReferenceRegions(goi_name, None, None, "GOI coordinates unavailable")


def _vector_anchor_positions(length: int, regions: ReferenceRegions, k: int) -> list[int]:
    if length < k:
        return [0]
    positions = []
    if not regions.has_goi:
        return sorted(set([0, max(0, length // 4), max(0, length // 2), max(0, 3 * length // 4)]))
    gs, ge = int(regions.goi_start), int(regions.goi_end)
    vector_intervals = [(0, gs), (ge, length)]
    for start, end in vector_intervals:
        span = end - start
        if span < k:
            continue
        positions.extend([
            start,
            start + max(0, (span - k) // 2),
            max(start, end - k),
        ])
    return sorted(set(max(0, min(length - k, p)) for p in positions))


def orient_query_by_backbone(reference: str, query: str, regions: ReferenceRegions, k: int = 31) -> dict:
    """Orient/rotate a circular assembly using vector-backbone anchors first.

    Whole-plasmid sequencing services often return a circular consensus that
    starts at an arbitrary coordinate or on the reverse-complement strand.
    Exact backbone k-mers are used to propose candidate rotations; the best
    candidate is then selected by whole-reference identity.
    """
    reference = (reference or "").upper()
    query = (query or "").upper()
    if not reference or not query:
        return {"sequence": query, "orientation": "forward", "rotation": 0, "anchor_matches": 0}
    k = max(15, min(int(k), len(reference), len(query)))
    positions = _vector_anchor_positions(len(reference), regions, k)
    candidates: list[tuple[str, int, str]] = []
    for orientation, oriented in (
        ("forward", query),
        ("reverse complement", str(Seq(query).reverse_complement())),
    ):
        seen = set()
        for ref_pos in positions:
            motif = reference[ref_pos:ref_pos + k]
            if len(motif) != k:
                continue
            start = 0
            while True:
                idx = oriented.find(motif, start)
                if idx < 0:
                    break
                # Query index corresponding to reference coordinate 0.
                rotation = (idx - ref_pos) % len(oriented)
                key = (orientation, rotation)
                if key not in seen:
                    seen.add(key)
                    rotated = oriented[rotation:] + oriented[:rotation]
                    candidates.append((orientation, rotation, rotated))
                start = idx + 1
        if not seen:
            candidates.append((orientation, 0, oriented))

    # Keep scoring bounded if repetitive anchors generated many candidates.
    candidates = candidates[:24]
    best = None
    for orientation, rotation, rotated in candidates:
        cmp = compare_sequences(reference, rotated)
        score = (cmp.identity, -(cmp.substitutions + cmp.insertions + cmp.deletions))
        if best is None or score > best[0]:
            best = (score, orientation, rotation, rotated, cmp)
    assert best is not None
    _, orientation, rotation, rotated, cmp = best
    return {
        "sequence": rotated,
        "orientation": orientation,
        "rotation": int(rotation),
        "anchor_matches": sum(1 for p in positions if reference[p:p + k] and reference[p:p + k] in rotated),
        "comparison": cmp,
    }


def _ref_region_for_position(pos0: int, regions: ReferenceRegions) -> str:
    if regions.has_goi and int(regions.goi_start) <= pos0 < int(regions.goi_end):
        return "GOI"
    return "Vector backbone"


def comparison_region_summary(result: ComparisonResult, regions: ReferenceRegions) -> list[dict]:
    """Summarize mismatches/indels by reference backbone, GOI, then whole vector."""
    stats = {
        "Vector backbone": {"matches": 0, "compared": 0, "substitutions": 0, "insertions": 0, "deletions": 0},
        "GOI": {"matches": 0, "compared": 0, "substitutions": 0, "insertions": 0, "deletions": 0},
    }
    ref_pos = -1
    last_region = "Vector backbone"
    for rb, qb in zip(result.aligned_reference, result.aligned_query):
        if rb != "-":
            ref_pos += 1
            region = _ref_region_for_position(ref_pos, regions)
            last_region = region
        else:
            region = last_region
        row = stats[region]
        if rb == "-" and qb != "-":
            row["insertions"] += 1
        elif rb != "-" and qb == "-":
            row["deletions"] += 1
            row["compared"] += 1
        elif rb != "-" and qb != "-":
            row["compared"] += 1
            if rb == qb:
                row["matches"] += 1
            else:
                row["substitutions"] += 1

    rows = []
    order = ["Vector backbone"]
    if regions.has_goi:
        order.append("GOI")
    for name in order:
        row = stats[name]
        compared = row["compared"]
        identity = 100.0 * row["matches"] / compared if compared else 0.0
        rows.append({
            "Region": name if name != "GOI" else regions.goi_name,
            "Identity (%)": round(identity, 4),
            "Substitutions": row["substitutions"],
            "Insertions": row["insertions"],
            "Deletions": row["deletions"],
        })
    rows.append({
        "Region": "Whole cloned vector",
        "Identity (%)": round(result.identity, 4),
        "Substitutions": result.substitutions,
        "Insertions": result.insertions,
        "Deletions": result.deletions,
    })
    return rows


def line_alignment_blocks(
    result: ComparisonResult,
    reference_name: str,
    query_name: str,
    width: int = 72,
) -> list[dict]:
    width = max(30, int(width))
    r = result.aligned_reference
    q = result.aligned_query
    blocks = []
    ref_pos = 0
    qry_pos = 0
    for i in range(0, len(r), width):
        rr = r[i:i + width]
        qq = q[i:i + width]
        ref_start = ref_pos + 1
        qry_start = qry_pos + 1
        ref_pos += sum(1 for c in rr if c != "-")
        qry_pos += sum(1 for c in qq if c != "-")
        marker = "".join("|" if a == b and a != "-" else " " if a == "-" or b == "-" else "*" for a, b in zip(rr, qq))
        blocks.append({
            "reference_name": reference_name,
            "query_name": query_name,
            "reference_start": ref_start,
            "reference_end": ref_pos,
            "query_start": qry_start,
            "query_end": qry_pos,
            "reference": rr,
            "marker": marker,
            "query": qq,
        })
    return blocks


def alignment_text(result: ComparisonResult, reference_name: str, query_name: str, width: int = 72) -> str:
    lines = []
    for block in line_alignment_blocks(result, reference_name, query_name, width):
        lines.append(f"{reference_name:<20} {block['reference_start']:>7}  {block['reference']}  {block['reference_end']:<7}")
        lines.append(f"{'match':<20} {'':>7}  {block['marker']}")
        lines.append(f"{query_name:<20} {block['query_start']:>7}  {block['query']}  {block['query_end']:<7}")
        lines.append("")
    return "\n".join(lines)


def _font(size: int, bold: bool = False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
    ]
    for path in candidates:
        try:
            return ImageFont.truetype(path, size=size)
        except OSError:  # nosec B110 - fall back to another font
            pass
    return ImageFont.load_default()


def comparison_visual_image(
    reference_length: int,
    result: ComparisonResult,
    regions: ReferenceRegions,
    reference_name: str,
    query_name: str,
    dpi: int = 300,
) -> Image.Image:
    scale = 2 if int(dpi) >= 600 else 1
    w, h = 1800 * scale, 920 * scale
    im = Image.new("RGB", (w, h), "white")
    d = ImageDraw.Draw(im)
    title_font = _font(42 * scale, True)
    label_font = _font(25 * scale, True)
    body_font = _font(22 * scale, False)
    small_font = _font(19 * scale, False)

    d.text((80 * scale, 55 * scale), "Sequenced Vector Confirmation", fill="#17324D", font=title_font)
    d.text((80 * scale, 115 * scale), f"Reference: {reference_name}   |   Sequenced: {query_name}", fill="#41576B", font=body_font)

    x0, x1 = 230 * scale, 1680 * scale
    track_w = x1 - x0
    y_ref, y_qry = 270 * scale, 390 * scale
    bar_h = 42 * scale
    vector_color = "#2B6CB0"
    goi_color = "#2F9E67"
    mismatch_color = "#C0392B"
    indel_color = "#D68910"

    d.text((80 * scale, y_ref), "Expected", fill="#17324D", font=label_font)
    d.text((80 * scale, y_qry), "Sequenced", fill="#17324D", font=label_font)
    d.rounded_rectangle((x0, y_ref, x1, y_ref + bar_h), radius=14 * scale, fill=vector_color)
    if regions.has_goi and reference_length:
        gx0 = x0 + int(track_w * int(regions.goi_start) / reference_length)
        gx1 = x0 + int(track_w * int(regions.goi_end) / reference_length)
        d.rectangle((gx0, y_ref, gx1, y_ref + bar_h), fill=goi_color)
        d.text((gx0, y_ref - 34 * scale), regions.goi_name, fill=goi_color, font=small_font)
    d.rounded_rectangle((x0, y_qry, x1, y_qry + bar_h), radius=14 * scale, fill="#DCE3E9")

    # Project variants onto the sequenced track using reference positions.
    for v in result.variants[:5000]:
        pos = max(1, int(v.ref_pos_1based)) - 1
        xx = x0 + int(track_w * min(reference_length - 1, pos) / max(1, reference_length - 1))
        color = indel_color if v.type in {"insertion", "deletion"} else mismatch_color
        d.line((xx, y_qry - 14 * scale, xx, y_qry + bar_h + 14 * scale), fill=color, width=max(2, 3 * scale))

    d.text((x0, y_qry + 75 * scale), "Mismatch", fill=mismatch_color, font=small_font)
    d.text((x0 + 180 * scale, y_qry + 75 * scale), "Insertion / deletion", fill=indel_color, font=small_font)
    d.text((x1 - 270 * scale, y_ref + 68 * scale), "Blue = vector backbone", fill=vector_color, font=small_font)
    if regions.has_goi:
        d.text((x1 - 270 * scale, y_ref + 98 * scale), f"Green = {regions.goi_name}", fill=goi_color, font=small_font)

    rows = comparison_region_summary(result, regions)
    y = 585 * scale
    d.text((80 * scale, y), "Region confirmation", fill="#17324D", font=label_font)
    y += 55 * scale
    cols = [80, 620, 910, 1140, 1360, 1570]
    headers = ["Region", "Identity", "Substitutions", "Insertions", "Deletions"]
    for j, text in enumerate(headers):
        d.text((cols[j] * scale, y), text, fill="#17324D", font=small_font)
    y += 42 * scale
    for row in rows:
        vals = [
            row["Region"], f"{row['Identity (%)']:.3f}%", str(row["Substitutions"]),
            str(row["Insertions"]), str(row["Deletions"]),
        ]
        for j, text in enumerate(vals):
            d.text((cols[j] * scale, y), text, fill="#263746", font=small_font)
        y += 40 * scale
    im.info["dpi"] = (int(dpi), int(dpi))
    return im


def image_bytes(image: Image.Image, fmt: str, dpi: int = 300) -> bytes:
    buf = BytesIO()
    fmt_u = fmt.upper()
    if fmt_u == "JPG":
        fmt_u = "JPEG"
    kwargs = {"dpi": (int(dpi), int(dpi))}
    if fmt_u in {"JPEG"}:
        kwargs["quality"] = 95
    image.save(buf, format=fmt_u, **kwargs)
    return buf.getvalue()


def comparison_visual_pdf(image: Image.Image, dpi: int = 300) -> bytes:
    img_buf = BytesIO()
    image.save(img_buf, format="PNG", dpi=(int(dpi), int(dpi)))
    img_buf.seek(0)
    out = BytesIO()
    page = landscape(A4)
    c = canvas.Canvas(out, pagesize=page)
    pw, ph = page
    margin = 12 * mm
    # Preserve aspect ratio inside page.
    iw, ih = image.size
    ratio = min((pw - 2 * margin) / iw, (ph - 2 * margin) / ih)
    dw, dh = iw * ratio, ih * ratio
    c.drawImage(
        ImageReader(img_buf),
        (pw - dw) / 2,
        (ph - dh) / 2,
        width=dw,
        height=dh,
        preserveAspectRatio=True,
        mask="auto",
    )
    c.save()
    return out.getvalue()


def line_alignment_pdf(
    result: ComparisonResult,
    reference_name: str,
    query_name: str,
    summary_rows: list[dict],
    metadata: dict,
    width: int = 72,
) -> bytes:
    buf = BytesIO()
    doc = SimpleDocTemplate(
        buf,
        pagesize=landscape(A4),
        leftMargin=12 * mm,
        rightMargin=12 * mm,
        topMargin=14 * mm,
        bottomMargin=14 * mm,
    )
    styles = getSampleStyleSheet()
    title = ParagraphStyle("cloneone_title", parent=styles["Title"], fontSize=17, textColor=colors.HexColor("#17324D"))
    body = ParagraphStyle("cloneone_body", parent=styles["BodyText"], fontSize=8.7, leading=11)
    mono = ParagraphStyle("cloneone_mono", parent=styles["Code"], fontName="Courier", fontSize=6.4, leading=8.0)
    story = [
        Paragraph("Sequenced Vector Confirmation — line-by-line alignment", title),
        Spacer(1, 3 * mm),
        Paragraph(f"<b>Reference:</b> {reference_name} &nbsp;&nbsp; <b>Sequenced:</b> {query_name}", body),
        Paragraph(f"<b>CloneOne:</b> {__version__}", body),
        Spacer(1, 4 * mm),
    ]
    data = [["Region", "Identity (%)", "Substitutions", "Insertions", "Deletions"]]
    for row in summary_rows:
        data.append([
            row["Region"], f"{row['Identity (%)']:.4f}", row["Substitutions"], row["Insertions"], row["Deletions"]
        ])
    table = Table(data, colWidths=[62 * mm, 32 * mm, 32 * mm, 28 * mm, 28 * mm])
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#17324D")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 8),
        ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#CAD5DF")),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
    ]))
    story += [table, Spacer(1, 5 * mm)]

    story.append(Paragraph("Alignment", ParagraphStyle("h", parent=styles["Heading2"], textColor=colors.HexColor("#17324D"))))
    for block in line_alignment_blocks(result, reference_name, query_name, width):
        # Paragraph preserves monospace when spaces are converted to non-breaking spaces.
        lines = [
            f"{reference_name:<18} {block['reference_start']:>7}  {block['reference']}  {block['reference_end']:<7}",
            f"{'match':<18} {'':>7}  {block['marker']}",
            f"{query_name:<18} {block['query_start']:>7}  {block['query']}  {block['query_end']:<7}",
        ]
        text = "<br/>".join(line.replace(" ", "&nbsp;") for line in lines)
        story += [Paragraph(text, mono), Spacer(1, 1.5 * mm)]

    story += [PageBreak(), Paragraph("Metadata", ParagraphStyle("mh", parent=styles["Heading2"], textColor=colors.HexColor("#17324D")))]
    for key, value in metadata.items():
        story.append(Paragraph(f"<b>{key}</b>: {str(value)}", body))
    doc.build(story)
    return buf.getvalue()


def summary_csv(summary_rows: list[dict]) -> str:
    sio = StringIO()
    writer = csv.DictWriter(sio, fieldnames=["Region", "Identity (%)", "Substitutions", "Insertions", "Deletions"])
    writer.writeheader()
    writer.writerows(summary_rows)
    return sio.getvalue()


def variants_csv(result: ComparisonResult) -> str:
    sio = StringIO()
    writer = csv.DictWriter(sio, fieldnames=["Type", "Reference position", "Reference", "Observed"])
    writer.writeheader()
    for v in result.variants:
        writer.writerow({
            "Type": v.type,
            "Reference position": v.ref_pos_1based,
            "Reference": v.ref,
            "Observed": v.alt,
        })
    return sio.getvalue()


def build_confirmation_zip(
    reference_sequence: str,
    query_sequence: str,
    result: ComparisonResult,
    regions: ReferenceRegions,
    reference_name: str,
    query_name: str,
    metadata: dict,
    dpi: int = 300,
) -> bytes:
    summary_rows = comparison_region_summary(result, regions)
    image = comparison_visual_image(len(reference_sequence), result, regions, reference_name, query_name, dpi=dpi)
    png = image_bytes(image, "PNG", dpi=dpi)
    visual_pdf = comparison_visual_pdf(image, dpi=dpi)
    align_pdf = line_alignment_pdf(result, reference_name, query_name, summary_rows, metadata)
    meta = dict(metadata)
    meta.update({
        "cloneone_version": __version__,
        "reference_name": reference_name,
        "sequenced_name": query_name,
        "reference_length": len(reference_sequence),
        "sequenced_length": len(query_sequence),
        "goi_name": regions.goi_name,
        "goi_start_1based": (int(regions.goi_start) + 1) if regions.has_goi else None,
        "goi_end_1based": int(regions.goi_end) if regions.has_goi else None,
        "goi_coordinate_source": regions.source,
        "summary": summary_rows,
    })
    ref_fa = f">{reference_name}\n{reference_sequence}\n"
    qry_fa = f">{query_name}\n{query_sequence}\n"

    buf = BytesIO()
    with ZipFile(buf, "w", ZIP_DEFLATED) as z:
        z.writestr("sequenced_vector_visual.png", png)
        z.writestr("sequenced_vector_visual.pdf", visual_pdf)
        z.writestr("line_by_line_alignment.pdf", align_pdf)
        z.writestr("confirmation_summary.csv", summary_csv(summary_rows))
        z.writestr("variants.csv", variants_csv(result))
        z.writestr("metadata.json", json.dumps(meta, indent=2))
        z.writestr("expected_annotated_reference.fasta", ref_fa)
        z.writestr("sequenced_vector.fasta", qry_fa)
        z.writestr(
            "README.txt",
            "CloneOne Sequenced Vector Confirmation package.\n"
            "Contains visual comparison, line-by-line alignment PDF, region summary, variants, metadata, and FASTA sequences.\n",
        )
    return buf.getvalue()
