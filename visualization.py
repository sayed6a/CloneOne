from __future__ import annotations
import math,html

COLORS={"backbone":"#B8C2CC","insert":"#2F80ED","restriction":"#EB5757","junction":"#9B51E0","feature":"#27AE60","variant":"#D35400"}

def plasmid_svg(length,insert_start=None,insert_end=None,features=None,size=430):
    if length<=0:return "<div>No sequence</div>"
    cx=cy=size/2;r=size*.31;stroke=18
    svg=[f'<svg viewBox="0 0 {size} {size}" width="100%">']
    svg.append(f'<circle cx="{cx}" cy="{cy}" r="{r}" fill="none" stroke="{COLORS["backbone"]}" stroke-width="{stroke}"/>')
    def arc(s,e,color,w):
        if e<s:e+=length
        span=e-s
        if span<=0:return
        a1=2*math.pi*(s/length)-math.pi/2;a2=2*math.pi*(e/length)-math.pi/2
        x1=cx+r*math.cos(a1);y1=cy+r*math.sin(a1);x2=cx+r*math.cos(a2);y2=cy+r*math.sin(a2)
        large=1 if span/length>.5 else 0
        svg.append(f'<path d="M{x1:.2f},{y1:.2f} A{r},{r} 0 {large} 1 {x2:.2f},{y2:.2f}" fill="none" stroke="{color}" stroke-width="{w}" stroke-linecap="round"/>')
    if insert_start is not None and insert_end is not None:arc(insert_start,insert_end,COLORS["insert"],22)
    for f in features or []:
        s=int(f.get("start",0));e=int(f.get("end",0))
        if 0<=s<length and e>s and e<=length:arc(s,e,COLORS["feature"],8)
    svg.append(f'<text x="{cx}" y="{cy-4}" text-anchor="middle" font-size="20" font-family="Arial" font-weight="700">Construct</text>')
    svg.append(f'<text x="{cx}" y="{cy+22}" text-anchor="middle" font-size="14" font-family="Arial" fill="#666">{length:,} bp</text></svg>')
    return "".join(svg)

def linear_map_svg(length,insert_start,insert_end,variant_positions=None,width=950,height=180):
    x0=50;x1=width-40;y=82;scale=(x1-x0)/max(1,length)
    svg=[f'<svg viewBox="0 0 {width} {height}" width="100%">']
    svg.append(f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" stroke="{COLORS["backbone"]}" stroke-width="14" stroke-linecap="round"/>')
    xs=x0+insert_start*scale;xe=x0+insert_end*scale
    svg.append(f'<line x1="{xs}" y1="{y}" x2="{xe}" y2="{y}" stroke="{COLORS["insert"]}" stroke-width="20"/>')
    for j in (xs,xe):svg.append(f'<line x1="{j}" y1="{y-25}" x2="{j}" y2="{y+25}" stroke="{COLORS["junction"]}" stroke-width="3"/>')
    for pos in variant_positions or []:
        x=x0+(pos-1)*scale
        svg.append(f'<circle cx="{x}" cy="{y+38}" r="4" fill="{COLORS["variant"]}"/>')
    svg.append(f'<text x="{x0}" y="162" font-size="10" font-family="Arial">1</text>')
    svg.append(f'<text x="{x1}" y="162" text-anchor="end" font-size="10" font-family="Arial">{length:,}</text></svg>')
    return "".join(svg)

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
