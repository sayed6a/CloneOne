from __future__ import annotations

import io
import math
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

from cloning_tools import ConstructResult
from feature_tools import remap_features_for_replacement


DNA_BASES = set("ATGC")
FRAME_LABELS = ("+1", "+2", "+3", "-1", "-2", "-3")


def normalize_strict_dna(text: str) -> str:
    """Normalize whitespace only; reject every non-ATGC character."""
    seq = "".join((text or "").split()).upper()
    invalid = sorted(set(seq) - DNA_BASES)
    if invalid:
        raise ValueError(
            "Invalid base(s): " + ", ".join(repr(x) for x in invalid[:20]) +
            ". Final-review editing accepts A, T, G and C only."
        )
    if not seq:
        raise ValueError("Sequence is empty.")
    return seq


def six_frame_translations(sequence: str) -> dict[str, str]:
    seq = normalize_strict_dna(sequence)
    rc = str(Seq(seq).reverse_complement())
    out: dict[str, str] = {}
    for frame in range(3):
        f = seq[frame:]
        f = f[: len(f) - (len(f) % 3)]
        out[f"+{frame + 1}"] = str(Seq(f).translate()) if f else ""
        r = rc[frame:]
        r = r[: len(r) - (len(r) % 3)]
        out[f"-{frame + 1}"] = str(Seq(r).translate()) if r else ""
    return out


def frame_sequence(sequence: str, frame_label: str) -> tuple[str, int, int]:
    """Return oriented DNA, frame offset, and strand for a six-frame label."""
    seq = normalize_strict_dna(sequence)
    if frame_label not in FRAME_LABELS:
        raise ValueError(f"Unknown translation frame: {frame_label}")
    strand = 1 if frame_label.startswith("+") else -1
    frame = int(frame_label[1:]) - 1
    oriented = seq if strand == 1 else str(Seq(seq).reverse_complement())
    return oriented, frame, strand


def codon_protein_rows(sequence: str, frame_label: str = "+1", start_nt: int = 0, window_nt: int = 180):
    """Return codon/amino-acid rows for a moving review window."""
    oriented, frame, strand = frame_sequence(sequence, frame_label)
    start = max(frame, int(start_nt))
    # Snap to the selected reading frame.
    start = frame + ((start - frame) // 3) * 3
    end = min(len(oriented), start + max(3, int(window_nt)))
    end -= (end - start) % 3
    codons = [oriented[i:i + 3] for i in range(start, end, 3)]
    aas = [str(Seq(c).translate()) for c in codons]
    return {
        "frame": frame_label,
        "strand": strand,
        "start": start,
        "end": end,
        "codons": codons,
        "amino_acids": aas,
    }


def construct_from_record(record: dict, sequence: str | None = None) -> ConstructResult:
    seq = (sequence or record.get("sequence") or "").upper()
    if not seq:
        return ConstructResult(False, "No sequence was loaded.")
    features = list(record.get("features") or [])
    topology = str(record.get("topology") or "linear").lower()
    return ConstructResult(
        True,
        "Sequence loaded for final annotation and review.",
        sequence=seq,
        insert_segment="",
        left_junction=None,
        right_junction=None,
        notes=[],
        features=features,
        metadata={
            "review_source": "uploaded",
            "source_filename": record.get("source_filename", ""),
            "source_format": record.get("format", "sequence"),
            "source_name": record.get("name", "sequence"),
            "topology": topology,
        },
    )



def apply_review_edit(cr: ConstructResult, start: int, end: int, replacement: str) -> ConstructResult:
    replacement = normalize_strict_dna(replacement) if replacement else ""
    start=max(0,int(start)); end=max(start,int(end))
    seq=cr.sequence[:start]+replacement+cr.sequence[end:]
    delta=len(replacement)-(end-start)
    lj,rj=cr.left_junction,cr.right_junction
    if lj is not None and rj is not None:
        if end <= lj:
            lj += delta; rj += delta
        elif start >= rj:
            pass
        else:
            if start < lj:
                lj=max(start,lj+delta)
            rj=max(lj,rj+delta)
    features=remap_features_for_replacement(cr.features or [],start,end,len(replacement))
    insert_segment=cr.insert_segment or ""
    if lj is not None and rj is not None and 0 <= lj <= rj <= len(seq):
        insert_segment=seq[lj:rj]
    return ConstructResult(
        True,"Final-review DNA edited.",seq,insert_segment,lj,rj,
        list(cr.notes or [])+[f"Edited {start+1}-{end}"],features,dict(cr.metadata or {}),
    )

def feature_identity(feature: dict) -> tuple:
    return (
        str(feature.get("type", "")),
        int(feature.get("start", 0) or 0),
        int(feature.get("end", 0) or 0),
        int(feature.get("strand", 0) or 0),
        str(feature.get("label", "")),
    )


def merge_features(*feature_sets: Iterable[dict]) -> list[dict]:
    out: list[dict] = []
    seen = set()
    for features in feature_sets:
        for feature in features or []:
            key = feature_identity(feature)
            if key in seen:
                continue
            seen.add(key)
            out.append(dict(feature))
    return out


def _record_features(rec: SeqRecord) -> list[dict]:
    features = []
    for f in rec.features:
        if f.type == "source":
            continue
        loc = f.location
        try:
            start = int(loc.start)
            end = int(loc.end)
            strand = int(loc.strand or 0)
        except Exception:
            continue
        quals = {k: [str(x) for x in (v if isinstance(v, list) else [v])] for k, v in (f.qualifiers or {}).items()}
        label = (quals.get("label") or quals.get("gene") or quals.get("locus_tag") or [f.type])[0]
        features.append({
            "type": f.type,
            "start": start,
            "end": end,
            "strand": strand,
            "label": str(label),
            "parts": [{"start": start, "end": end, "strand": strand}],
            "qualifiers": quals,
        })
    return features


def prokka_available() -> bool:
    return bool(shutil.which("prokka"))


@dataclass
class ProkkaResult:
    success: bool
    message: str
    genbank: str = ""
    gff: str = ""
    proteins_fasta: str = ""
    features: list[dict] | None = None
    stdout: str = ""
    stderr: str = ""


def run_prokka(sequence: str, name: str = "CloneOne_clone") -> ProkkaResult:
    """Run a locally installed Prokka executable and return its annotation files.

    CloneOne deliberately treats Prokka as an optional external program.  It is
    not downloaded or installed silently.
    """
    if not prokka_available():
        return ProkkaResult(False, "Prokka is not installed or is not available on PATH.")
    seq = normalize_strict_dna(sequence)
    prefix = re.sub(r"[^A-Za-z0-9_.-]+", "_", name or "CloneOne_clone")[:40] or "CloneOne_clone"
    with tempfile.TemporaryDirectory(prefix="cloneone_prokka_") as td:
        td_path = Path(td)
        fasta = td_path / "input.fasta"
        fasta.write_text(f">{prefix}\n{seq}\n")
        cmd = ["prokka", "--outdir", str(td_path / "out"), "--prefix", prefix, "--force", str(fasta)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            return ProkkaResult(False, "Prokka annotation failed.", stdout=proc.stdout, stderr=proc.stderr)
        outdir = td_path / "out"
        gbk_path = outdir / f"{prefix}.gbk"
        gff_path = outdir / f"{prefix}.gff"
        faa_path = outdir / f"{prefix}.faa"
        if not gbk_path.exists():
            return ProkkaResult(False, "Prokka completed but no GenBank output was found.", stdout=proc.stdout, stderr=proc.stderr)
        gbk = gbk_path.read_text(errors="replace")
        gff = gff_path.read_text(errors="replace") if gff_path.exists() else ""
        faa = faa_path.read_text(errors="replace") if faa_path.exists() else ""
        rec = SeqIO.read(io.StringIO(gbk), "genbank")
        return ProkkaResult(
            True,
            f"Prokka annotated {len(_record_features(rec))} features.",
            genbank=gbk,
            gff=gff,
            proteins_fasta=faa,
            features=_record_features(rec),
            stdout=proc.stdout,
            stderr=proc.stderr,
        )


PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
]


def feature_color(feature: dict) -> str:
    token = f"{feature.get('type','')}|{feature.get('label','')}"
    return PALETTE[sum(ord(c) for c in token) % len(PALETTE)]


def _polar(cx: float, cy: float, r: float, angle_deg: float) -> tuple[float, float]:
    a = math.radians(angle_deg - 90.0)
    return cx + r * math.cos(a), cy + r * math.sin(a)


def _angle(bp: int, length: int) -> float:
    return 360.0 * (int(bp) % max(1, length)) / max(1, length)


def _svg_arc_path(cx, cy, r, start_deg, end_deg):
    while end_deg <= start_deg:
        end_deg += 360.0
    x1, y1 = _polar(cx, cy, r, start_deg)
    x2, y2 = _polar(cx, cy, r, end_deg)
    large = 1 if (end_deg - start_deg) > 180 else 0
    return f"M {x1:.2f} {y1:.2f} A {r:.2f} {r:.2f} 0 {large} 1 {x2:.2f} {y2:.2f}"


def _feature_segments(feature: dict, length: int) -> list[tuple[int,int,int]]:
    parts=feature.get("parts") or []
    segments=[]
    for part in parts:
        start=max(0,min(length,int(part.get("start",0) or 0)))
        end=max(0,min(length,int(part.get("end",0) or 0)))
        if end>start:
            segments.append((start,end,int(part.get("strand",feature.get("strand",0)) or 0)))
    if segments:
        return segments
    start=max(0,min(length,int(feature.get("start",0) or 0)))
    end=max(0,min(length,int(feature.get("end",0) or 0)))
    return [(start,end,int(feature.get("strand",0) or 0))] if end>start else []


def annotated_plasmid_svg(sequence_length: int, features: list[dict] | None, title: str = "Final cloned vector") -> str:
    length = max(1, int(sequence_length))
    cx = cy = 270
    r = 165
    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="540" height="540" viewBox="0 0 540 540">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#252525" stroke-width="2"/>',
    ]
    for f in features or []:
        segments=_feature_segments(f,length)
        if not segments:
            continue
        strand=int(f.get("strand",0) or segments[0][2] or 0)
        color=feature_color(f)
        for start_bp,end_bp,_seg_strand in segments:
            a1,a2=_angle(start_bp,length),_angle(end_bp,length)
            if a2<=a1:
                a2+=360
            path=_svg_arc_path(cx,cy,r,a1,a2)
            parts.append(f'<path d="{path}" fill="none" stroke="{color}" stroke-width="13" stroke-linecap="butt"/>')
        head_seg=segments[-1] if strand>=0 else segments[0]
        head_angle=_angle(head_seg[1],length) if strand>=0 else _angle(head_seg[0],length)
        tx,ty=_polar(cx,cy,r+(12 if strand>=0 else -12),head_angle)
        x1,y1=_polar(cx,cy,r,head_angle-2.8)
        x2,y2=_polar(cx,cy,r,head_angle+2.8)
        parts.append(f'<polygon points="{x1:.1f},{y1:.1f} {x2:.1f},{y2:.1f} {tx:.1f},{ty:.1f}" fill="{color}"/>')
        label_seg=max(segments,key=lambda x:x[1]-x[0])
        mid=(_angle(label_seg[0],length)+_angle(label_seg[1],length))/2.0
        lx,ly=_polar(cx,cy,r+38,mid)
        label=str(f.get("label") or f.get("type") or "feature")
        anchor="start" if lx>=cx else "end"
        safe=label.replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
        parts.append(f'<text x="{lx:.1f}" y="{ly:.1f}" font-family="Arial,sans-serif" font-size="12" text-anchor="{anchor}" dominant-baseline="middle">{safe}</text>')
    safe_title = str(title).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    parts.append(f'<text x="{cx}" y="{cy-5}" font-family="Arial,sans-serif" font-weight="700" font-size="18" text-anchor="middle">{safe_title}</text>')
    parts.append(f'<text x="{cx}" y="{cy+20}" font-family="Arial,sans-serif" font-size="14" text-anchor="middle">{length:,} bp</text>')
    parts.append('</svg>')
    return "".join(parts)


def _load_font(size: int):
    from PIL import ImageFont
    for name in ("DejaVuSans.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(name, size=size)
        except Exception:
            pass
    return ImageFont.load_default()


def annotated_plasmid_raster(sequence_length: int, features: list[dict] | None, title: str, fmt: str = "PNG", dpi: int = 300) -> bytes:
    from PIL import Image, ImageDraw

    dpi = 600 if int(dpi) >= 600 else 300
    size = 3600 if dpi == 600 else 1800
    scale = size / 540.0
    im = Image.new("RGB", (size, size), "white")
    d = ImageDraw.Draw(im)
    cx = cy = size / 2
    r = 165 * scale
    d.ellipse((cx-r, cy-r, cx+r, cy+r), outline="#252525", width=max(2, int(2*scale)))
    label_font = _load_font(max(14, int(12*scale)))
    title_font = _load_font(max(20, int(18*scale)))
    bp_font = _load_font(max(16, int(14*scale)))
    length = max(1, int(sequence_length))
    for f in features or []:
        segments=_feature_segments(f,length)
        if not segments:
            continue
        color=feature_color(f)
        bbox=(cx-r,cy-r,cx+r,cy+r)
        for start_bp,end_bp,_seg_strand in segments:
            a1,a2=_angle(start_bp,length)-90,_angle(end_bp,length)-90
            if a2<=a1:
                a2+=360
            d.arc(bbox,start=a1,end=a2,fill=color,width=max(5,int(13*scale)))
        strand=int(f.get("strand",0) or segments[0][2] or 0)
        head_seg=segments[-1] if strand>=0 else segments[0]
        head=_angle(head_seg[1],length) if strand>=0 else _angle(head_seg[0],length)
        tx,ty=_polar(cx,cy,r+(12*scale if strand>=0 else -12*scale),head)
        p1=_polar(cx,cy,r,head-2.8);p2=_polar(cx,cy,r,head+2.8)
        d.polygon([p1,p2,(tx,ty)],fill=color)
        label_seg=max(segments,key=lambda x:x[1]-x[0])
        mid=(_angle(label_seg[0],length)+_angle(label_seg[1],length))/2
        lx,ly=_polar(cx,cy,r+40*scale,mid)
        label=str(f.get("label") or f.get("type") or "feature")
        anchor="la" if lx>=cx else "ra"
        try:
            d.text((lx,ly),label,fill="black",font=label_font,anchor=anchor)
        except Exception:
            box=d.textbbox((0,0),label,font=label_font);w=box[2]-box[0]
            d.text((lx if lx>=cx else lx-w,ly),label,fill="black",font=label_font)
    try:
        d.text((cx, cy-10*scale), str(title), fill="black", font=title_font, anchor="mm")
        d.text((cx, cy+20*scale), f"{length:,} bp", fill="black", font=bp_font, anchor="mm")
    except Exception:
        pass
    bio = io.BytesIO()
    format_name = fmt.upper()
    save_kwargs = {"dpi": (dpi, dpi)}
    if format_name in {"JPG", "JPEG"}:
        format_name = "JPEG"
        save_kwargs["quality"] = 95
    elif format_name in {"TIF", "TIFF"}:
        format_name = "TIFF"
        save_kwargs["compression"] = "tiff_lzw"
    im.save(bio, format=format_name, **save_kwargs)
    return bio.getvalue()


def annotated_plasmid_pdf(sequence_length: int, features: list[dict] | None, title: str) -> bytes:
    from reportlab.pdfgen import canvas
    from reportlab.lib.pagesizes import letter
    from reportlab.lib.colors import HexColor, black

    bio = io.BytesIO()
    c = canvas.Canvas(bio, pagesize=letter)
    width, height = letter
    cx, cy, r = width/2, height/2, 170
    c.setStrokeColor(black); c.setLineWidth(1.5); c.circle(cx, cy, r, stroke=1, fill=0)
    length = max(1, int(sequence_length))
    for f in features or []:
        segments=_feature_segments(f,length)
        if not segments:
            continue
        c.setStrokeColor(HexColor(feature_color(f)));c.setLineWidth(11)
        for start_bp,end_bp,_seg_strand in segments:
            a1=90-_angle(start_bp,length)
            extent=-360.0*(end_bp-start_bp)/length
            c.arc(cx-r,cy-r,cx+r,cy+r,startAng=a1,extent=extent)
        label_seg=max(segments,key=lambda x:x[1]-x[0])
        mid=_angle((label_seg[0]+label_seg[1])//2,length)
        lx,ly=_polar(cx,cy,r+35,mid)
        c.setFillColor(black);c.setFont("Helvetica",9)
        label=str(f.get("label") or f.get("type") or "feature")
        if lx>=cx:c.drawString(lx,ly,label)
        else:c.drawRightString(lx,ly,label)
    c.setFillColor(black); c.setFont("Helvetica-Bold", 16); c.drawCentredString(cx, cy+5, str(title))
    c.setFont("Helvetica", 11); c.drawCentredString(cx, cy-15, f"{length:,} bp")
    c.showPage(); c.save()
    return bio.getvalue()
