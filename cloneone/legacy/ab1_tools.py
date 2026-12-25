from __future__ import annotations

import math
from dataclasses import dataclass, field
from io import BytesIO
from typing import Optional

from Bio import SeqIO


@dataclass
class AB1Record:
    name:str
    sequence:str
    qualities:list
    peak_locations:list
    traces:dict
    channel_order:str
    source_tags:dict
    channel_order_source:str="assumed"
    warnings:list=field(default_factory=list)

def _first(raw, keys, default=None):
    for k in keys:
        if k in raw and raw[k] is not None:
            return raw[k]
    return default

def _to_list(value):
    if value is None:
        return []
    try:
        return list(value)
    except Exception:
        return []

def parse_ab1_bytes(raw_bytes:bytes, name:str="trace.ab1") -> AB1Record:
    """
    Parse an ABI/AB1 chromatogram with Biopython.

    Traces are mapped to bases using the ABI dye-order tag when available.
    Common ABI files store analyzed trace channels in DATA9-DATA12 and
    base positions in PLOC2 / base calls in PBAS2 / quality in PCON2.
    """
    rec = SeqIO.read(BytesIO(raw_bytes), "abi")
    raw = rec.annotations.get("abif_raw", {}) or {}

    seq = str(rec.seq).upper()
    qualities = list(rec.letter_annotations.get("phred_quality", []))

    if not qualities:
        qraw = _first(raw, ["PCON2","PCON1"], [])
        qualities = _to_list(qraw)
        if qualities and len(qualities) > len(seq):
            qualities = qualities[:len(seq)]

    peak_locations = _to_list(_first(raw, ["PLOC2","PLOC1"], []))
    if peak_locations and len(peak_locations) > len(seq):
        peak_locations = peak_locations[:len(seq)]

    # The dye order decides which trace channel is drawn as which base, so an assumed
    # order must never be presented as one read from the file.
    warnings = []
    raw_order = _first(raw, ["FWO_1","FWO_2"], None)
    order_source = "file"
    if isinstance(raw_order, bytes):
        try:
            raw_order = raw_order.decode("ascii", errors="ignore")
        except Exception as exc:
            warnings.append(f"The dye-order tag could not be decoded ({type(exc).__name__}); channels were assumed to be GATC.")
            raw_order = None
    dye_order = str(raw_order or "").strip()
    if not dye_order:
        if raw_order is not None and not warnings:
            warnings.append("The dye-order tag was empty; channels were assumed to be GATC.")
        elif raw_order is None and not warnings:
            warnings.append("This file carries no dye-order tag (FWO_1/FWO_2); channels were assumed to be GATC.")
        dye_order, order_source = "GATC", "assumed"
    elif sorted(dye_order.upper()) != list("ACGT"):
        warnings.append(f"The dye-order tag {dye_order!r} is not a permutation of A/C/G/T; missing channels were padded with GATC.")
        order_source = "file (incomplete)"

    # Most modern ABI files use DATA9..DATA12 for analyzed traces.
    channels = []
    for tag in ["DATA9","DATA10","DATA11","DATA12"]:
        vals = _to_list(raw.get(tag))
        if vals:
            channels.append(vals)

    # Fallback to DATA1..DATA4 on older files.
    if len(channels) < 4:
        channels = []
        for tag in ["DATA1","DATA2","DATA3","DATA4"]:
            vals = _to_list(raw.get(tag))
            if vals:
                channels.append(vals)

    traces = {}
    if len(channels) >= 4:
        order = (dye_order + "GATC")[:4]
        for base, vals in zip(order, channels[:4]):
            traces[base.upper()] = vals
    else:
        warnings.append(
            f"{len(channels)} of 4 trace channels were found in DATA9-DATA12 or DATA1-DATA4, "
            "so no channel could be assigned to a base and the chromatogram is empty. "
            "Base calls and quality values are unaffected."
        )

    # Ensure stable keys for downstream display.
    for base in "ACGT":
        traces.setdefault(base, [])

    return AB1Record(
        name=name,
        sequence=seq,
        qualities=qualities,
        peak_locations=peak_locations,
        traces=traces,
        channel_order=dye_order,
        channel_order_source=order_source,
        warnings=warnings,
        source_tags={
            "sample_name": rec.annotations.get("sample_well") or rec.annotations.get("sample_name") or "",
            "machine_model": rec.annotations.get("machine_model") or "",
            "run_start": rec.annotations.get("run_start") or "",
        },
    )

def quality_summary(qualities):
    if not qualities:
        return {
            "mean_q":0.0,"median_q":0.0,"min_q":0,"max_q":0,
            "q20_fraction":0.0,"q30_fraction":0.0
        }
    qs=sorted(int(q) for q in qualities)
    n=len(qs)
    median = qs[n//2] if n%2 else (qs[n//2-1]+qs[n//2])/2
    return {
        "mean_q":sum(qs)/n,
        "median_q":median,
        "min_q":min(qs),
        "max_q":max(qs),
        "q20_fraction":sum(q>=20 for q in qs)/n,
        "q30_fraction":sum(q>=30 for q in qs)/n,
    }

def suggested_trim(qualities, min_q=20, window=10):
    """
    Suggest left/right base trimming using a moving average Q threshold.
    Returns number of bases to trim from left and right.
    """
    if not qualities:
        return 0,0
    q=[float(x) for x in qualities]
    n=len(q)
    w=max(1,min(int(window),n))

    left=0
    found=False
    for i in range(0,n-w+1):
        if sum(q[i:i+w])/w >= min_q:
            left=i
            found=True
            break
    if not found:
        return n,0

    right=0
    found=False
    for i in range(n-w,-1,-1):
        if sum(q[i:i+w])/w >= min_q:
            right=n-(i+w)
            found=True
            break
    if not found:
        right=0
    return left,max(0,right)

def trace_window_html(record:AB1Record, base_start:int, base_end:int, width=980, height=320):
    """
    Render an SVG chromatogram for selected base-call coordinates.
    base_start/base_end are 0-based half-open base indices.
    """
    base_start=max(0,int(base_start))
    base_end=min(len(record.sequence),int(base_end))
    if base_end <= base_start:
        return "<div>No trace window selected.</div>"

    if not record.peak_locations or not any(record.traces.values()):
        return "<div>Trace channel data are not available in this AB1 file.</div>"

    peak = record.peak_locations
    if base_start >= len(peak):
        return "<div>Peak-location data do not cover this region.</div>"
    last_index=min(base_end-1,len(peak)-1)

    x_start=max(0,int(peak[base_start])-12)
    x_end=int(peak[last_index])+12
    if x_end<=x_start:
        x_end=x_start+1

    max_y=1
    for b in "ACGT":
        vals=record.traces.get(b,[])
        if vals and x_start < len(vals):
            seg=vals[x_start:min(x_end,len(vals))]
            if seg:
                max_y=max(max_y,max(seg))

    colors={"A":"#2E7D32","C":"#1565C0","G":"#212121","T":"#D32F2F"}
    left_margin=38
    top_margin=20
    bottom_margin=58
    plot_w=width-left_margin-20
    plot_h=height-top_margin-bottom_margin

    def sx(x):
        return left_margin + (x-x_start)/(x_end-x_start)*plot_w
    def sy(y):
        return top_margin + plot_h - (float(y)/max_y)*plot_h

    svg=[f'<svg viewBox="0 0 {width} {height}" width="100%" xmlns="http://www.w3.org/2000/svg">']
    svg.append(f'<rect x="0" y="0" width="{width}" height="{height}" fill="white"/>')
    svg.append(f'<line x1="{left_margin}" y1="{top_margin+plot_h}" x2="{width-20}" y2="{top_margin+plot_h}" stroke="#B0BEC5"/>')

    for b in "ACGT":
        vals=record.traces.get(b,[])
        if not vals:
            continue
        lo=max(0,x_start);hi=min(x_end,len(vals))
        if hi-lo<2:
            continue
        pts=[]
        step=max(1,(hi-lo)//1800)
        for x in range(lo,hi,step):
            pts.append(f"{sx(x):.2f},{sy(vals[x]):.2f}")
        svg.append(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{colors[b]}" stroke-width="1.5"/>')

    # Base calls, coordinates, and quality.
    for i in range(base_start,min(base_end,len(peak),len(record.sequence))):
        x=sx(peak[i])
        base=record.sequence[i]
        q=record.qualities[i] if i < len(record.qualities) else None
        svg.append(f'<text x="{x:.2f}" y="{height-36}" text-anchor="middle" font-size="13" font-family="monospace" font-weight="700" fill="{colors.get(base,"#555")}">{base}</text>')
        if q is not None:
            svg.append(f'<text x="{x:.2f}" y="{height-21}" text-anchor="middle" font-size="8.5" font-family="Arial" fill="#78909C">{int(q)}</text>')
        if (i+1)%10==0:
            svg.append(f'<text x="{x:.2f}" y="{height-7}" text-anchor="middle" font-size="8" font-family="Arial" fill="#90A4AE">{i+1}</text>')

    svg.append('</svg>')
    return "".join(svg)

def quality_track_html(qualities, width=980, height=180):
    if not qualities:
        return "<div>No Phred-quality values available.</div>"
    qs=[float(q) for q in qualities]
    maxq=max(max(qs),40.0)
    x0=40;x1=width-20;y0=20;y1=height-30
    sx=(x1-x0)/max(1,len(qs)-1)
    pts=[]
    for i,q in enumerate(qs):
        x=x0+i*sx
        y=y1-(q/maxq)*(y1-y0)
        pts.append(f"{x:.1f},{y:.1f}")
    q20_y=y1-(20/maxq)*(y1-y0)
    q30_y=y1-(30/maxq)*(y1-y0)
    return (
        f'<svg viewBox="0 0 {width} {height}" width="100%">'
        f'<rect x="0" y="0" width="{width}" height="{height}" fill="white"/>'
        f'<line x1="{x0}" y1="{q20_y}" x2="{x1}" y2="{q20_y}" stroke="#FFB300" stroke-dasharray="4 4"/>'
        f'<line x1="{x0}" y1="{q30_y}" x2="{x1}" y2="{q30_y}" stroke="#43A047" stroke-dasharray="4 4"/>'
        f'<polyline points="{" ".join(pts)}" fill="none" stroke="#1565C0" stroke-width="2"/>'
        f'<text x="{x0+3}" y="{q20_y-3}" font-size="9" fill="#A66A00">Q20</text>'
        f'<text x="{x0+3}" y="{q30_y-3}" font-size="9" fill="#2E7D32">Q30</text>'
        f'<text x="{x0}" y="{height-8}" font-size="9">1</text>'
        f'<text x="{x1}" y="{height-8}" text-anchor="end" font-size="9">{len(qs)}</text>'
        '</svg>'
    )
