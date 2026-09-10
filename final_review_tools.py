from __future__ import annotations

import io
import math
import re
from pathlib import Path
from typing import Iterable

from Bio.Seq import Seq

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
            "source_record_id": record.get("record_id", ""),
            "source_record_name": record.get("record_name", ""),
            "source_description": record.get("description", ""),
            "source_annotations": dict(record.get("annotations") or {}),
            "source_dbxrefs": list(record.get("dbxrefs") or []),
            "topology": topology,
            "source_annotation_count": len(features),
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



def suggested_gene_name(record: dict | None) -> str:
    """Return the best metadata-derived gene/GOI name from an uploaded record.

    Annotated gene/CDS labels are preferred.  A meaningful FASTA/record name is
    used only when no feature-level gene metadata is available. Generic parser
    placeholders are ignored so the UI can require a user-supplied name.
    """
    if not record:
        return ""
    generic={"", "sequence", "record", "unknown", "<unknown>", ".", "pasted_sequence"}
    for feature in record.get("features") or []:
        if str(feature.get("type","")).lower() not in {"cds","gene","misc_feature"}:
            continue
        qualifiers=feature.get("qualifiers") or {}
        for key in ("gene","label","name","locus_tag","product"):
            values=qualifiers.get(key) or []
            if not isinstance(values,(list,tuple)):
                values=[values]
            for value in values:
                text=str(value or "").strip()
                if text and text.lower() not in generic:
                    return text
        label=str(feature.get("label") or "").strip()
        if label and label.lower() not in generic:
            return label
    name=str(record.get("name") or "").strip()
    if name and name.lower() not in generic and not name.lower().startswith("unnamed"):
        return name
    return ""


def goi_annotation_feature(cr: ConstructResult, name: str) -> dict | None:
    """Build the default GOI feature from CloneOne's known ligation boundaries."""
    if cr.left_junction is None or cr.right_junction is None:
        return None
    start=int(cr.left_junction); end=int(cr.right_junction)
    if not (0 <= start < end <= len(cr.sequence)):
        return None
    label=(name or "GOI").strip() or "GOI"
    return {
        "type":"CDS", "start":start, "end":end, "strand":1, "label":label,
        "parts":[{"start":start,"end":end,"strand":1}],
        "qualifiers":{
            "gene":[label],
            "note":["GOI region derived from CloneOne ligation boundaries; verify the feature name and reading frame before final use."],
        },
    }


def metadata_auto_annotations(cr: ConstructResult, goi_name: str = "") -> list[dict]:
    """Return source annotations plus a named GOI feature when junctions are known."""
    features=list(cr.features or [])
    goi=goi_annotation_feature(cr,goi_name or str((cr.metadata or {}).get("goi_name") or "GOI"))
    if goi is not None:
        # Avoid duplicate insertion-region annotations from repeated clicks.
        same_region=lambda f: int(f.get("start",-1))==goi["start"] and int(f.get("end",-1))==goi["end"]
        if not any(same_region(f) and str(f.get("label","")).lower()==goi["label"].lower() for f in features):
            features=merge_features(features,[goi])
    return features


PALETTE = [
    "#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F",
    "#EDC948", "#B07AA1", "#FF9DA7", "#9C755F", "#BAB0AC",
]


def feature_color(feature: dict) -> str:
    explicit=str(feature.get("color") or "")
    if re.fullmatch(r"#[0-9A-Fa-f]{6}",explicit):
        return explicit.upper()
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


def _map_features(features: list[dict] | None, length: int) -> list[dict]:
    """Return biologically useful map features, preserving source metadata separately.

    GenBank ``source`` features commonly span the entire plasmid and obscure
    every other annotation when rendered as a feature arc, so they remain in
    metadata tables but are intentionally omitted from the circular feature map.
    """
    out=[]
    for feature in features or []:
        if str(feature.get("type","")).lower()=="source":
            continue
        if _feature_segments(feature,length):
            out.append(feature)
    return out


def _feature_strand(feature: dict, segments: list[tuple[int,int,int]]) -> int:
    strand=int(feature.get("strand",0) or 0)
    if strand in (-1,1):
        return strand
    strands={int(seg[2]) for seg in segments if int(seg[2]) in (-1,1)}
    return next(iter(strands)) if len(strands)==1 else 0


def _short_label(feature: dict, limit: int = 34) -> str:
    label=str(feature.get("label") or feature.get("type") or "feature").strip()
    return label if len(label)<=limit else label[:max(1,limit-1)].rstrip()+"…"


def _label_layout(features: list[dict], length: int, cx: float, cy: float, r: float,
                  top: float, bottom: float, left_x: float, right_x: float) -> list[dict]:
    """Place circular-map labels in non-overlapping left/right lanes."""
    entries=[]
    for feature in features:
        segments=_feature_segments(feature,length)
        if not segments:
            continue
        label_seg=max(segments,key=lambda seg:seg[1]-seg[0])
        mid_bp=(label_seg[0]+label_seg[1])/2.0
        angle=360.0*mid_bp/max(1,length)
        sx,sy=_polar(cx,cy,r+22,angle)
        side="right" if sx>=cx else "left"
        entries.append({
            "feature":feature,
            "segments":segments,
            "strand":_feature_strand(feature,segments),
            "angle":angle,"sx":sx,"sy":sy,"side":side,
            "desired_y":sy,
            "label":_short_label(feature),
            "color":feature_color(feature),
            "label_x":right_x if side=="right" else left_x,
        })
    for side in ("left","right"):
        group=[e for e in entries if e["side"]==side]
        group.sort(key=lambda e:e["desired_y"])
        if not group:
            continue
        available=max(1.0,bottom-top)
        gap=min(20.0, available/max(1,len(group)-1)) if len(group)>1 else 20.0
        gap=max(12.0,gap)
        ys=[]
        for i,e in enumerate(group):
            y=max(top,min(bottom,e["desired_y"]))
            if ys:
                y=max(y,ys[-1]+gap)
            ys.append(y)
        if ys[-1]>bottom:
            shift=ys[-1]-bottom
            ys=[y-shift for y in ys]
        for i in range(len(ys)-2,-1,-1):
            ys[i]=min(ys[i],ys[i+1]-gap)
        if ys[0]<top:
            shift=top-ys[0]
            ys=[y+shift for y in ys]
        for e,y in zip(group,ys):
            e["label_y"]=max(top,min(bottom,y))
    return entries


def _arrow_points(cx: float, cy: float, radius: float, angle_deg: float, strand: int,
                  length: float = 11.0, width: float = 6.0):
    """Return a tangent arrow head that follows plasmid coordinate direction."""
    a=math.radians(angle_deg-90.0)
    x=cx+radius*math.cos(a); y=cy+radius*math.sin(a)
    dx,dy=-math.sin(a),math.cos(a)
    if strand<0:
        dx,dy=-dx,-dy
    nx,ny=-dy,dx
    tip=(x+dx*length,y+dy*length)
    b1=(x-dx*length*0.45+nx*width,y-dy*length*0.45+ny*width)
    b2=(x-dx*length*0.45-nx*width,y-dy*length*0.45-ny*width)
    return tip,b1,b2


def annotated_plasmid_svg(sequence_length: int, features: list[dict] | None, title: str = "Final cloned vector") -> str:
    """Render a strand-aware circular map with collision-free external labels."""
    length=max(1,int(sequence_length))
    width,height=760,620
    cx,cy,r=380,310,165
    map_features=_map_features(features,length)
    labels=_label_layout(map_features,length,cx,cy,r,48,height-48,145,615)
    parts=[
        f'<svg xmlns="http://www.w3.org/2000/svg" width="100%" viewBox="0 0 {width} {height}" role="img" aria-label="Annotated plasmid map">',
        '<rect width="100%" height="100%" fill="white"/>',
        f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="#30343B" stroke-width="2"/>',
    ]
    for entry in labels:
        strand=entry["strand"]
        color=entry["color"]
        for start_bp,end_bp,part_strand in entry["segments"]:
            effective=int(part_strand or strand or 0)
            radius=r+8 if effective>0 else (r-8 if effective<0 else r)
            a1,a2=_angle(start_bp,length),_angle(end_bp,length)
            if a2<=a1:a2+=360
            parts.append(f'<path d="{_svg_arc_path(cx,cy,radius,a1,a2)}" fill="none" stroke="{color}" stroke-width="11" stroke-linecap="round"/>')
            if effective:
                head_angle=_angle(end_bp,length) if effective>0 else _angle(start_bp,length)
                tip,b1,b2=_arrow_points(cx,cy,radius,head_angle,effective)
                parts.append(f'<polygon points="{tip[0]:.1f},{tip[1]:.1f} {b1[0]:.1f},{b1[1]:.1f} {b2[0]:.1f},{b2[1]:.1f}" fill="{color}"/>')

    for entry in labels:
        side=entry["side"]
        elbow_x=585 if side=="right" else 175
        label_x=entry["label_x"]
        label_y=entry["label_y"]
        anchor="start" if side=="right" else "end"
        line_end=label_x-7 if side=="right" else label_x+7
        safe=(entry["label"].replace("&","&amp;").replace("<","&lt;").replace(">","&gt;"))
        direction="→" if entry["strand"]>0 else ("←" if entry["strand"]<0 else "")
        parts.append(
            f'<polyline points="{entry["sx"]:.1f},{entry["sy"]:.1f} {elbow_x:.1f},{label_y:.1f} {line_end:.1f},{label_y:.1f}" '
            f'fill="none" stroke="{entry["color"]}" stroke-width="1.2"/>'
        )
        parts.append(
            f'<text x="{label_x:.1f}" y="{label_y:.1f}" font-family="Arial,sans-serif" font-size="11.5" '
            f'text-anchor="{anchor}" dominant-baseline="middle" fill="#20252B">{direction} {safe}</text>'
        )
    safe_title=str(title).replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")
    parts.append(f'<text x="{cx}" y="{cy-6}" font-family="Arial,sans-serif" font-weight="700" font-size="18" text-anchor="middle">{safe_title}</text>')
    parts.append(f'<text x="{cx}" y="{cy+19}" font-family="Arial,sans-serif" font-size="13" text-anchor="middle" fill="#555">{length:,} bp</text>')
    parts.append(f'<text x="{cx}" y="{cy+42}" font-family="Arial,sans-serif" font-size="10.5" text-anchor="middle" fill="#6A737D">outer track = sense (+) · inner track = antisense (−)</text>')
    parts.append('</svg>')
    return "".join(parts)


def _load_font(size: int):
    from PIL import ImageFont
    for name in ("DejaVuSans.ttf", "Arial.ttf"):
        try:
            return ImageFont.truetype(name,size=size)
        except Exception:
            pass
    return ImageFont.load_default()


def annotated_plasmid_raster(sequence_length: int, features: list[dict] | None, title: str, fmt: str = "PNG", dpi: int = 300) -> bytes:
    from PIL import Image, ImageDraw

    dpi=600 if int(dpi)>=600 else 300
    base_w,base_h=760,620
    scale=dpi/100.0
    size=(int(base_w*scale),int(base_h*scale))
    im=Image.new("RGB",size,"white")
    d=ImageDraw.Draw(im)
    cx,cy,r=380*scale,310*scale,165*scale
    length=max(1,int(sequence_length))
    map_features=_map_features(features,length)
    labels=_label_layout(map_features,length,380,310,165,48,572,145,615)
    d.ellipse((cx-r,cy-r,cx+r,cy+r),outline="#30343B",width=max(2,int(2*scale)))
    label_font=_load_font(max(12,int(11.5*scale)))
    title_font=_load_font(max(18,int(18*scale)))
    bp_font=_load_font(max(13,int(13*scale)))
    small_font=_load_font(max(10,int(10.5*scale)))

    for entry in labels:
        strand=entry["strand"]
        color=entry["color"]
        for start_bp,end_bp,part_strand in entry["segments"]:
            effective=int(part_strand or strand or 0)
            radius=(165+(8 if effective>0 else (-8 if effective<0 else 0)))*scale
            bbox=(cx-radius,cy-radius,cx+radius,cy+radius)
            a1,a2=_angle(start_bp,length)-90,_angle(end_bp,length)-90
            if a2<=a1:a2+=360
            d.arc(bbox,start=a1,end=a2,fill=color,width=max(5,int(11*scale)))
            if effective:
                head_angle=_angle(end_bp,length) if effective>0 else _angle(start_bp,length)
                tip,b1,b2=_arrow_points(cx,cy,radius,head_angle,effective,11*scale,6*scale)
                d.polygon([tip,b1,b2],fill=color)

    for entry in labels:
        side=entry["side"]
        sx,sy=entry["sx"]*scale,entry["sy"]*scale
        ly=entry["label_y"]*scale
        elbow=(585 if side=="right" else 175)*scale
        lx=entry["label_x"]*scale
        line_end=lx-7*scale if side=="right" else lx+7*scale
        d.line([(sx,sy),(elbow,ly),(line_end,ly)],fill=entry["color"],width=max(1,int(1.2*scale)))
        direction="→" if entry["strand"]>0 else ("←" if entry["strand"]<0 else "")
        text=(direction+" "+entry["label"]).strip()
        try:
            anchor="lm" if side=="right" else "rm"
            d.text((lx,ly),text,fill="#20252B",font=label_font,anchor=anchor)
        except Exception:
            box=d.textbbox((0,0),text,font=label_font); tw=box[2]-box[0]
            d.text((lx if side=="right" else lx-tw,ly),text,fill="#20252B",font=label_font)
    try:
        d.text((cx,cy-6*scale),str(title),fill="#20252B",font=title_font,anchor="mm")
        d.text((cx,cy+19*scale),f"{length:,} bp",fill="#555",font=bp_font,anchor="mm")
        d.text((cx,cy+42*scale),"outer track = sense (+) · inner track = antisense (−)",fill="#6A737D",font=small_font,anchor="mm")
    except Exception:
        pass
    bio=io.BytesIO()
    format_name=fmt.upper()
    save_kwargs={"dpi":(dpi,dpi)}
    if format_name in {"JPG","JPEG"}:
        format_name="JPEG"; save_kwargs["quality"]=95
    elif format_name in {"TIF","TIFF"}:
        format_name="TIFF"; save_kwargs["compression"]="tiff_lzw"
    im.save(bio,format=format_name,**save_kwargs)
    return bio.getvalue()


def annotated_plasmid_pdf(sequence_length: int, features: list[dict] | None, title: str) -> bytes:
    from reportlab.pdfgen import canvas
    from reportlab.lib.pagesizes import letter, landscape
    from reportlab.lib.colors import HexColor, black

    bio=io.BytesIO()
    page=landscape(letter)
    c=canvas.Canvas(bio,pagesize=page)
    width,height=page
    sx,sy=width/760.0,height/620.0
    scale=min(sx,sy)
    ox=(width-760*scale)/2; oy=(height-620*scale)/2
    X=lambda x:ox+x*scale
    Y=lambda y:height-(oy+y*scale)
    cx,cy,r=380,310,165
    length=max(1,int(sequence_length))
    map_features=_map_features(features,length)
    labels=_label_layout(map_features,length,cx,cy,r,48,572,145,615)
    c.setStrokeColor(black); c.setLineWidth(1.5); c.circle(X(cx),Y(cy),r*scale,stroke=1,fill=0)

    for entry in labels:
        strand=entry["strand"]
        c.setStrokeColor(HexColor(entry["color"])); c.setLineWidth(9*scale)
        for start_bp,end_bp,part_strand in entry["segments"]:
            effective=int(part_strand or strand or 0)
            radius=r+(8 if effective>0 else (-8 if effective<0 else 0))
            a1=90-_angle(start_bp,length)
            extent=-360.0*(end_bp-start_bp)/length
            c.arc(X(cx-radius),Y(cy+radius),X(cx+radius),Y(cy-radius),startAng=a1,extent=extent)
            if effective:
                head_angle=_angle(end_bp,length) if effective>0 else _angle(start_bp,length)
                tip,b1,b2=_arrow_points(cx,cy,radius,head_angle,effective)
                path=c.beginPath(); path.moveTo(X(tip[0]),Y(tip[1])); path.lineTo(X(b1[0]),Y(b1[1])); path.lineTo(X(b2[0]),Y(b2[1])); path.close()
                c.setFillColor(HexColor(entry["color"])); c.drawPath(path,stroke=0,fill=1)

    for entry in labels:
        side=entry["side"]
        elbow=585 if side=="right" else 175
        lx=entry["label_x"]; ly=entry["label_y"]
        line_end=lx-7 if side=="right" else lx+7
        c.setStrokeColor(HexColor(entry["color"])); c.setLineWidth(0.8)
        c.line(X(entry["sx"]),Y(entry["sy"]),X(elbow),Y(ly)); c.line(X(elbow),Y(ly),X(line_end),Y(ly))
        c.setFillColor(black); c.setFont("Helvetica",8.2)
        direction="->" if entry["strand"]>0 else ("<-" if entry["strand"]<0 else "")
        text=(direction+" "+entry["label"]).strip()
        if side=="right": c.drawString(X(lx),Y(ly)-3,text)
        else: c.drawRightString(X(lx),Y(ly)-3,text)
    c.setFillColor(black); c.setFont("Helvetica-Bold",14); c.drawCentredString(X(cx),Y(cy)-2,str(title))
    c.setFont("Helvetica",10); c.drawCentredString(X(cx),Y(cy+20)-2,f"{length:,} bp")
    c.setFont("Helvetica",7.5); c.drawCentredString(X(cx),Y(cy+42)-2,"outer track = sense (+) | inner track = antisense (-)")
    c.showPage(); c.save()
    return bio.getvalue()
