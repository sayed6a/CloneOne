
from __future__ import annotations

import html

CATEGORY = {
    "start_codon":{"label":"Start codon","color":"#D32F2F"},
    "codon_optimization":{"label":"Host-fit codon change","color":"#1565C0"},
    "five_prime_adaptation":{"label":"Host-fit codon change","color":"#1565C0"},
    "restriction_site_correction":{"label":"Host-fit codon change","color":"#1565C0"},
    "n_terminal_tag":{"label":"N-terminal tag / component","color":"#2E7D32"},
    "c_terminal_tag":{"label":"C-terminal tag / component","color":"#7B1FA2"},
    "tag":{"label":"Tag / component","color":"#2E7D32"},
    "stop_codon":{"label":"Stop codon","color":"#EF6C00"},
    "manual":{"label":"Manual edit","color":"#FBC02D"},
}

DISPLAY_CATEGORY = {
    "five_prime_adaptation":"codon_optimization",
    "restriction_site_correction":"codon_optimization",
}

def legend_html(categories=None):
    categories=categories or list(CATEGORY)
    out=["<div style='display:flex;flex-wrap:wrap;gap:10px 16px;font-family:Arial,sans-serif;margin:8px 0 12px;'>"]
    seen=set()
    for key in categories:
        key=DISPLAY_CATEGORY.get(key,key)
        if key in seen or key not in CATEGORY:
            continue
        seen.add(key)
        meta=CATEGORY[key]
        out.append(
            f"<div style='display:flex;align-items:center;gap:6px;'>"
            f"<span style='width:12px;height:12px;border-radius:3px;background:{meta['color']};display:inline-block;'></span>"
            f"<span style='font-size:12px;color:var(--co-muted,#455A64);'>{html.escape(meta['label'])}</span></div>"
        )
    out.append("</div>")
    return "".join(out)

def final_construct_html(sequence, design_changes, optimization_changes, codons_per_line=18):
    """Render the final CDS with design additions taking precedence over codon-level edits."""
    intervals=[]
    for ch in design_changes or []:
        if ch.get("annotation_only") or not ch.get("final"):
            continue
        start=int(ch.get("start",0)); end=int(ch.get("end",start))
        if end<=start:
            continue
        intervals.append((start,end,ch.get("category","manual"),ch))

    opt_by_start={int(ch.get("start",-1)):ch for ch in optimization_changes or []}
    line_chars=codons_per_line*3
    chunks=[]
    for line_start in range(0,len(sequence),line_chars):
        line_end=min(len(sequence),line_start+line_chars)
        line=[]
        for i in range(line_start,line_end,3):
            codon=sequence[i:min(i+3,line_end)]
            chosen=None
            for a,b,cat,ch in intervals:
                if i < b and i+len(codon) > a:
                    chosen=(cat,ch)
                    break
            if chosen is None and i in opt_by_start:
                ch=opt_by_start[i]
                chosen=(DISPLAY_CATEGORY.get(ch.get("category"),ch.get("category","manual")),ch)
            if chosen:
                cat,ch=chosen
                cat=DISPLAY_CATEGORY.get(cat,cat)
                meta=CATEGORY.get(cat,CATEGORY["manual"])
                reason=ch.get("reason","")
                original=ch.get("original","")
                final=ch.get("final","")
                title=reason
                if original or final:
                    title=f"{original or 'added'} → {final or 'removed'} | {reason}"
                line.append(
                    f"<span title='{html.escape(title)}' style='background:{meta['color']}22;"
                    f"border-bottom:3px solid {meta['color']};border-radius:3px;padding:1px 2px;margin-right:3px;'>"
                    f"{html.escape(codon)}</span>"
                )
            else:
                line.append(f"<span style='padding:1px 2px;margin-right:3px;color:#546E7A;'>{html.escape(codon)}</span>")
        chunks.append(
            f"<div style='display:flex;gap:10px;align-items:flex-start;margin-bottom:5px;'>"
            f"<div style='min-width:68px;color:#90A4AE;font-size:11px;padding-top:3px;'>{line_start+1:,}</div>"
            f"<div style='font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:13px;line-height:1.8;'>"
            f"{''.join(line)}</div></div>"
        )
    return "<div style='border:1px solid #D9E2EA;border-radius:10px;padding:12px;background:white;color:#16324f;'>"+"".join(chunks)+"</div>"

def highlighted_sequence_html(sequence, changes, codons_per_line=20):
    by_start={ch["start"]:ch for ch in changes or []}
    line_chars=codons_per_line*3
    chunks=[]
    for line_start in range(0,len(sequence),line_chars):
        line_end=min(len(sequence),line_start+line_chars)
        line=[]
        for i in range(line_start,line_end,3):
            codon=sequence[i:min(i+3,line_end)]
            ch=by_start.get(i)
            if ch:
                meta=CATEGORY.get(ch["category"],CATEGORY["manual"])
                title=f"Codon {ch.get('codon_number','')}: {ch.get('original','')} → {ch.get('final','')} | {ch.get('reason','')}"
                line.append(
                    f"<span title='{html.escape(title)}' style='background:{meta['color']}22;"
                    f"border-bottom:3px solid {meta['color']};border-radius:3px;padding:1px 2px;margin-right:3px;'>"
                    f"{html.escape(codon)}</span>"
                )
            else:
                line.append(f"<span style='padding:1px 2px;margin-right:3px;color:#546E7A;'>{html.escape(codon)}</span>")
        chunks.append(
            f"<div style='display:flex;gap:10px;align-items:flex-start;margin-bottom:5px;'>"
            f"<div style='min-width:68px;color:#90A4AE;font-size:11px;padding-top:3px;'>{line_start+1:,}</div>"
            f"<div style='font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:13px;line-height:1.8;'>"
            f"{''.join(line)}</div></div>"
        )
    return "<div style='border:1px solid #D9E2EA;border-radius:10px;padding:12px;background:white;color:#16324f;'>"+"".join(chunks)+"</div>"

def original_vs_final_html(original, final, changes, codons_per_line=16):
    change_map={ch["start"]:ch for ch in changes or []}
    rows=["<div style='font-family:Arial,sans-serif;border:1px solid #D9E2EA;border-radius:10px;padding:12px;background:white;color:#16324f;'>"]
    n_codons=max(len(original),len(final))//3
    for c0 in range(0,n_codons,codons_per_line):
        c1=min(n_codons,c0+codons_per_line)
        o=[];f=[]
        for ci in range(c0,c1):
            i=ci*3
            oc=original[i:i+3];fc=final[i:i+3]
            ch=change_map.get(i)
            if ch:
                meta=CATEGORY.get(ch["category"],CATEGORY["manual"])
                o.append(f"<span style='padding:1px 2px;margin-right:3px;background:#ECEFF1;border-radius:3px;'>{html.escape(oc)}</span>")
                f.append(f"<span style='padding:1px 2px;margin-right:3px;background:{meta['color']}22;border-bottom:3px solid {meta['color']};border-radius:3px;'>{html.escape(fc)}</span>")
            else:
                o.append(f"<span style='padding:1px 2px;margin-right:3px;color:#607D8B;'>{html.escape(oc)}</span>")
                f.append(f"<span style='padding:1px 2px;margin-right:3px;color:#607D8B;'>{html.escape(fc)}</span>")
        rows.append(
            f"<div style='margin-bottom:10px;'><div style='font-size:11px;color:#78909C;'>Codons {c0+1}-{c1}</div>"
            f"<div style='display:grid;grid-template-columns:72px 1fr;gap:8px;margin-top:3px;'>"
            f"<div style='font-weight:700;color:#455A64;'>Original</div><div style='font-family:monospace;line-height:1.8;'>{''.join(o)}</div>"
            f"<div style='font-weight:700;color:#12355B;'>Final</div><div style='font-family:monospace;line-height:1.8;'>{''.join(f)}</div>"
            f"</div></div>"
        )
    rows.append("</div>")
    return "".join(rows)

def change_density_html(length, changes, width=980, height=120):
    if length<=0:
        return "<div>No sequence.</div>"
    bins=80
    counts=[0]*bins
    cats=[set() for _ in range(bins)]
    for ch in changes or []:
        mid=(ch["start"]+ch["end"])/2
        b=min(bins-1,int(mid/length*bins))
        counts[b]+=1
        cats[b].add(ch["category"])
    maxc=max(max(counts),1)
    x0=30;ybase=height-28
    bw=(width-50)/bins
    svg=[f"<svg viewBox='0 0 {width} {height}' width='100%'>",
         f"<line x1='{x0}' y1='{ybase}' x2='{width-20}' y2='{ybase}' stroke='#B0BEC5'/>"]
    for i,c in enumerate(counts):
        if c<=0: continue
        cat=next(iter(cats[i])) if cats[i] else "manual"
        color=CATEGORY.get(cat,CATEGORY["manual"])["color"]
        h=(c/maxc)*55
        x=x0+i*bw
        svg.append(f"<rect x='{x:.1f}' y='{ybase-h:.1f}' width='{max(1,bw-1):.1f}' height='{h:.1f}' fill='{color}' opacity='0.8'/>")
    svg += [
        f"<text x='{x0}' y='{height-8}' font-size='9' fill='#78909C'>1</text>",
        f"<text x='{width-20}' y='{height-8}' text-anchor='end' font-size='9' fill='#78909C'>{length:,}</text>",
        "</svg>"
    ]
    return "".join(svg)


def architecture_html(design):
    n=[x["name"] for x in design.n_components]
    c=[x["name"] for x in design.c_components]
    blocks=[]
    for name in n:
        blocks.append(("component",name))
    blocks.append(("target","TARGET CDS"))
    for name in c:
        blocks.append(("component",name))
    blocks.append(("stop","STOP"))

    parts=["<div style='font-family:Arial,sans-serif;border:1px solid #D9E2EA;border-radius:12px;padding:16px;background:#fff;'>",
           "<div style='font-size:12px;color:#78909C;margin-bottom:10px;'>Expression architecture</div>",
           "<div style='display:flex;align-items:center;gap:7px;flex-wrap:wrap;'>"]
    for i,(kind,label) in enumerate(blocks):
        if kind=="target":
            color="#1565C0"
        elif kind=="stop":
            color="#C62828"
        else:
            color="#2E7D32"
        parts.append(f"<div style='background:{color}18;border:1px solid {color};color:{color};"
                     f"border-radius:8px;padding:8px 10px;font-weight:700;font-size:12px;'>{html.escape(label)}</div>")
        if i < len(blocks)-1:
            parts.append("<div style='color:#90A4AE;font-size:18px;'>→</div>")
    parts.append("</div></div>")
    return "".join(parts)

def full_design_change_table_rows(design_changes, optimization_changes):
    rows=[]
    for ch in design_changes or []:
        if ch.get("annotation_only"):
            continue
        rows.append({
            "Position":ch.get("position_1based"),
            "Original":ch.get("original",""),
            "Final":ch.get("final",""),
            "Category":ch.get("category","").replace("_"," "),
            "Reason":ch.get("reason",""),
            "Protein changed":"Yes" if ch.get("protein_changed") else "No",
        })
    for ch in optimization_changes or []:
        rows.append({
            "Position":ch.get("position_1based"),
            "Original":ch.get("original",""),
            "Final":ch.get("final",""),
            "Category":ch.get("category","").replace("_"," "),
            "Reason":ch.get("reason",""),
            "Protein changed":"Yes" if ch.get("protein_changed") else "No",
        })
    return rows
