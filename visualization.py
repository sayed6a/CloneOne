from __future__ import annotations

import html
import io
import math
import re

from construct_review_tools import feature_label

COLORS={"backbone":"#8B95A1","insert":"#2F80ED","restriction":"#EB5757","junction":"#9B51E0","feature":"#27AE60","variant":"#D35400"}
FEATURE_COLORS={
    "insert":"#2F80ED","cds":"#2E8B57","gene":"#2E8B57","origin":"#7E57C2",
    "promoter":"#00A6A6","terminator":"#D95F59","mcs":"#F2994A","tag":"#C79A00",
    "resistance":"#B04A8B","other":"#657786",
}


def _feature_category(f):
    typ=str(f.get("type","")).lower(); label=feature_label(f).lower()
    if label=="insert" or "desired gene" in label:return "insert"
    if "multiple cloning" in label or label=="mcs" or " mcs" in label:return "mcs"
    if "ori" in label or "origin" in typ or "rep_origin" in typ:return "origin"
    if "promoter" in typ or "promoter" in label:return "promoter"
    if "terminator" in typ or "terminator" in label:return "terminator"
    if "tag" in label or "his6" in label or "flag" in label:return "tag"
    if any(x in label for x in ("kan","amp","bla","neo","chlor","tet")) and any(x in label for x in ("res","kan","amp","bla","neo","cat","tet")):
        return "resistance"
    if typ in {"cds","gene"}:return typ
    return "other"


def _feature_parts(f,length):
    parts=f.get("parts") or [{"start":f.get("start",0),"end":f.get("end",0),"strand":f.get("strand",1)}]
    out=[]
    for p in parts:
        s=max(0,min(length,int(p.get("start",0))));e=max(0,min(length,int(p.get("end",0))))
        if e>s:out.append((s,e,int(p.get("strand",f.get("strand",0)) or 0)))
    return out


def _feature_color(f):
    explicit=str(f.get("color") or "")
    if re.fullmatch(r"#[0-9A-Fa-f]{6}",explicit):
        return explicit.upper()
    return FEATURE_COLORS.get(_feature_category(f),FEATURE_COLORS["other"])


def plasmid_svg(length,insert_start=None,insert_end=None,features=None,size=520,title="Construct"):
    """Independently designed circular feature map with directional feature arrows."""
    if length<=0:return "<div>No sequence</div>"
    cx=cy=size/2;r=size*.31
    svg=[f'<svg viewBox="0 0 {size} {size}" width="100%" role="img" aria-label="Construct feature map">']
    svg.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="{COLORS["backbone"]}" stroke-width="4"/>')
    def point(pos,rad=r):
        a=2*math.pi*(pos/length)-math.pi/2
        return cx+rad*math.cos(a),cy+rad*math.sin(a),a
    def arc_path(s,e,rad):
        span=e-s
        a1=2*math.pi*(s/length)-math.pi/2;a2=2*math.pi*(e/length)-math.pi/2
        x1=cx+rad*math.cos(a1);y1=cy+rad*math.sin(a1);x2=cx+rad*math.cos(a2);y2=cy+rad*math.sin(a2)
        large=1 if span/length>.5 else 0
        return f'M{x1:.2f},{y1:.2f} A{rad},{rad} 0 {large} 1 {x2:.2f},{y2:.2f}'
    def triangle(pos,strand,color,rad):
        x,y,a=point(pos,rad)
        if strand>=0:dx,dy=-math.sin(a),math.cos(a)
        else:dx,dy=math.sin(a),-math.cos(a)
        nx,ny=-dy,dx
        tip=(x+dx*10,y+dy*10);b1=(x-dx*7+nx*7,y-dy*7+ny*7);b2=(x-dx*7-nx*7,y-dy*7-ny*7)
        return f'<polygon points="{tip[0]:.1f},{tip[1]:.1f} {b1[0]:.1f},{b1[1]:.1f} {b2[0]:.1f},{b2[1]:.1f}" fill="{color}"/>'
    fs=list(features or [])
    if insert_start is not None and insert_end is not None and not any(_feature_category(f)=="insert" for f in fs):
        fs.append({"type":"misc_feature","start":insert_start,"end":insert_end,"strand":1,"label":"insert"})
    # largest first gives small features a chance to sit visibly above them
    fs.sort(key=lambda f:-(int(f.get("end",0))-int(f.get("start",0))))
    for idx,f in enumerate(fs):
        color=_feature_color(f);strand=int(f.get("strand",0) or 0)
        rad=r + (idx%3-1)*13
        parts=_feature_parts(f,length)
        for pi,(s,e,pstrand) in enumerate(parts):
            effective=pstrand or strand
            svg.append(f'<path d="{arc_path(s,e,rad)}" fill="none" stroke="{color}" stroke-width="12" stroke-linecap="round"/>')
            if effective:
                arrow_pos=e if effective>0 else s
                svg.append(triangle(arrow_pos,effective,color,rad))
        if parts:
            s,e,_=parts[0]; mid=(s+e)/2
            lx,ly,_=point(mid,r+58+(idx%2)*15)
            label=html.escape(feature_label(f)[:28]); orient="→" if strand>0 else ("←" if strand<0 else "")
            anchor="start" if lx>=cx else "end"
            svg.append(f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" font-size="11" font-family="Arial" fill="#30343B">{label} {orient}</text>')
    svg.append(f'<text x="{cx}" y="{cy-5}" text-anchor="middle" font-size="18" font-family="Arial" font-weight="700">{html.escape(title)}</text>')
    svg.append(f'<text x="{cx}" y="{cy+20}" text-anchor="middle" font-size="13" font-family="Arial" fill="#666">{length:,} bp</text>')
    svg.append('</svg>')
    return "".join(svg)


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
    """Render the canonical CloneOne circular-map structure as a raster export."""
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
    inline_font = _load_font(max(7, 10 * scale))
    external_font = _load_font(max(8, 10 * scale))
    for entry in layout["features"]:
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
                    (cx - radius, cy - radius, cx + radius, cy + radius),
                    outline=entry["color"],
                    width=max(3, int(feature_width)),
                )
            else:
                if end_angle <= start_angle:
                    end_angle += 360
                draw.arc(
                    (cx - radius, cy - radius, cx + radius, cy + radius),
                    start=start_angle,
                    end=end_angle,
                    fill=entry["color"],
                    width=max(3, int(feature_width)),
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
        line_end_x = item["label_x"] - 7 if item["side"] == "right" else item["label_x"] + 7
        line_end = (line_end_x * scale, item["label_y"] * scale)
        draw.line((source, elbow, line_end), fill=item["color"], width=max(1, int(1.2 * scale)))
        anchor = "lm" if item["side"] == "right" else "rm"
        draw.text(
            (item["label_x"] * scale, item["label_y"] * scale),
            item["label"],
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
        8.0,
        min(18.0, layout["radius"] * 1.5 / max(1.0, len(title_text) * 0.58)),
    )
    title_font = _load_font(title_size * scale)
    length_font = _load_font(max(12.0, min(18.0, layout["radius"] * 0.095)) * scale)
    draw.text((cx, cy - 7 * scale), title_text, fill="#203038", font=title_font, anchor="mm")
    draw.text(
        (cx, cy + 22 * scale),
        f"{sequence_length:,} bp",
        fill="#52636A",
        font=length_font,
        anchor="mm",
    )
    output = io.BytesIO()
    format_name = str(fmt or "PNG").upper()
    image.save(output, format=format_name)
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


def linear_map_svg(length,insert_start=None,insert_end=None,variant_positions=None,width=1000,height=190,features=None,viewport_start=None,viewport_end=None):
    """Independently designed whole-construct linear overview with collision-aware labels.

    Feature arrows stay close to the backbone, while labels are distributed over
    multiple lanes with short leader lines. This prevents dense plasmid maps from
    writing GOI/vector feature names on top of one another when switching from
    circular to linear view.
    """
    if length<=0:return "<div>No sequence</div>"
    x0=55;x1=width-35;y=92;scale=(x1-x0)/max(1,length)
    svg=[f'<svg viewBox="0 0 {width} {height}" width="100%" role="img" aria-label="Linear construct browser overview">']
    if viewport_start is not None and viewport_end is not None:
        vx=x0+max(0,viewport_start)*scale;vw=max(2,(min(length,viewport_end)-max(0,viewport_start))*scale)
        svg.append(f'<rect x="{vx:.1f}" y="18" width="{vw:.1f}" height="142" rx="4" fill="#DCEBFF" opacity="0.75"/>')
    svg.append(f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" stroke="{COLORS["backbone"]}" stroke-width="3"/>')
    fs=list(features or [])
    if insert_start is not None and insert_end is not None and not any(_feature_category(f)=="insert" for f in fs):
        fs.append({"type":"misc_feature","start":insert_start,"end":insert_end,"strand":1,"label":"insert"})

    rendered=[]
    for i,f in enumerate(fs):
        color=_feature_color(f);strand=int(f.get("strand",0) or 0)
        parts=_feature_parts(f,length)
        for s,e,pstrand in parts:
            st=pstrand or strand; xs=x0+s*scale;xe=x0+e*scale
            yy=61 if st>=0 else 123;h=14
            if st>0:
                tip=min(10,max(4,(xe-xs)*.25)); pts=f'{xs:.1f},{yy-h/2:.1f} {max(xs,xe-tip):.1f},{yy-h/2:.1f} {xe:.1f},{yy:.1f} {max(xs,xe-tip):.1f},{yy+h/2:.1f} {xs:.1f},{yy+h/2:.1f}'
            elif st<0:
                tip=min(10,max(4,(xe-xs)*.25)); pts=f'{xe:.1f},{yy-h/2:.1f} {min(xe,xs+tip):.1f},{yy-h/2:.1f} {xs:.1f},{yy:.1f} {min(xe,xs+tip):.1f},{yy+h/2:.1f} {xe:.1f},{yy+h/2:.1f}'
            else:
                pts=f'{xs:.1f},{yy-h/2:.1f} {xe:.1f},{yy-h/2:.1f} {xe:.1f},{yy+h/2:.1f} {xs:.1f},{yy+h/2:.1f}'
            svg.append(f'<polygon points="{pts}" fill="{color}" opacity="0.95"/>')
        if parts:
            s,e,_=max(parts,key=lambda p:p[1]-p[0]);mid=x0+((s+e)/2)*scale
            rendered.append({"mid":mid,"strand":strand,"label":html.escape(feature_label(f)[:28]),"color":color})

    # Place labels in multiple lanes; estimated text extents avoid collisions.
    top_lanes=[18,31,44]
    bottom_lanes=[145,158,171]
    lane_ends_top=[-1e9]*len(top_lanes); lane_ends_bottom=[-1e9]*len(bottom_lanes)
    for item in sorted(rendered,key=lambda x:x["mid"]):
        label=item["label"];mid=item["mid"];strand=item["strand"]
        est=max(28,min(150,len(label)*5.2)); left=mid-est/2; right=mid+est/2
        lanes=top_lanes if strand>=0 else bottom_lanes
        ends=lane_ends_top if strand>=0 else lane_ends_bottom
        lane_idx=None
        for j,last_end in enumerate(ends):
            if left>last_end+8:
                lane_idx=j;break
        if lane_idx is None:
            lane_idx=min(range(len(ends)),key=lambda j:ends[j])
        label_y=lanes[lane_idx];ends[lane_idx]=right
        feature_y=54 if strand>=0 else 130
        leader_end=label_y+3 if strand>=0 else label_y-9
        svg.append(f'<line x1="{mid:.1f}" y1="{feature_y}" x2="{mid:.1f}" y2="{leader_end}" stroke="#9AA3AD" stroke-width="0.8"/>')
        svg.append(f'<text x="{mid:.1f}" y="{label_y}" text-anchor="middle" font-size="9" font-family="Arial" fill="#30343B">{label}</text>')

    for pos in variant_positions or []:
        x=x0+(pos-1)*scale;svg.append(f'<circle cx="{x}" cy="{y}" r="4" fill="{COLORS["variant"]}"/>')
    for frac in (0,.25,.5,.75,1):
        x=x0+(x1-x0)*frac;bp=1 if frac==0 else round(length*frac)
        svg.append(f'<line x1="{x:.1f}" y1="{y-5}" x2="{x:.1f}" y2="{y+5}" stroke="#606872" stroke-width="1"/>')
        svg.append(f'<text x="{x:.1f}" y="187" text-anchor="middle" font-size="9" font-family="Arial" fill="#606872">{bp:,}</text>')
    svg.append('</svg>')
    return "".join(svg)


def sequence_window_html(sequence,start0,end0,signals=None,bases_per_line=60):
    seq=(sequence or "").upper();start0=max(0,start0);end0=min(len(seq),end0); signals=signals or []
    signal_map={}
    for sig in signals:
        p0=int(sig["position"])-1
        for offset in range(3):signal_map[p0+offset]=sig
    lines=[]
    for line_start in range(start0,end0,bases_per_line):
        line_end=min(end0,line_start+bases_per_line);chunks=[]
        for p in range(line_start,line_end):
            b=html.escape(seq[p]);sig=signal_map.get(p)
            if sig and sig.get("kind")=="start":b=f'<span style="background:#D9EAD3;color:#21610B;font-weight:700">{b}</span>'
            elif sig and sig.get("kind")=="stop":b=f'<span style="background:#F4CCCC;color:#990000;font-weight:700">{b}</span>'
            chunks.append(b)
        spaced=''.join(chunks)
        lines.append(f'<div><span style="display:inline-block;width:72px;color:#697386">{line_start+1:>7}</span><span>{spaced}</span><span style="display:inline-block;margin-left:12px;color:#697386">{line_end}</span></div>')
    return '<div style="font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:14px;line-height:1.65;overflow-x:auto;white-space:nowrap;border:1px solid #E1E5EA;border-radius:8px;padding:10px;background:#FBFCFE">'+''.join(lines)+'</div>'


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
