from __future__ import annotations

import csv
from io import BytesIO, StringIO

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import mm
from reportlab.platypus import (
    KeepTogether,
    PageBreak,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

from cloneone import __version__

BRAND_BLUE=colors.HexColor("#1565C0")
BRAND_CYAN=colors.HexColor("#00A6D6")
BRAND_DARK=colors.HexColor("#12355B")
PASS=colors.HexColor("#E8F5E9")
WARN=colors.HexColor("#FFF8E1")
FAIL=colors.HexColor("#FFEBEE")

def _draw_logo(canvas,x,y,scale=1.0):
    canvas.saveState()
    canvas.setLineWidth(2*scale)
    canvas.setStrokeColor(BRAND_BLUE)
    canvas.ellipse(x, y, x+28*scale, y+14*scale)
    canvas.setStrokeColor(BRAND_CYAN)
    canvas.ellipse(x, y+10*scale, x+28*scale, y+24*scale)
    canvas.setFillColor(BRAND_CYAN)
    canvas.circle(x+14*scale,y+12*scale,2.5*scale,fill=1,stroke=0)
    canvas.setFillColor(BRAND_DARK)
    canvas.setFont("Helvetica-Bold",18*scale)
    canvas.drawString(x+36*scale,y+8*scale,"Clone")
    canvas.setFillColor(BRAND_CYAN)
    canvas.drawString(x+84*scale,y+8*scale,"One")
    canvas.setFillColor(colors.HexColor("#607D8B"))
    canvas.setFont("Helvetica",7.5*scale)
    canvas.drawString(x+37*scale,y-2*scale,"Design - Build - Verify")
    canvas.restoreState()

def _header_footer(canvas,doc):
    width,height=A4
    _draw_logo(canvas,18*mm,height-25*mm,0.75)
    canvas.setStrokeColor(colors.HexColor("#DDE5ED"))
    canvas.line(18*mm,height-30*mm,width-18*mm,height-30*mm)
    canvas.setFont("Helvetica",8)
    canvas.setFillColor(colors.HexColor("#78909C"))
    canvas.drawRightString(width-18*mm,10*mm,f"CloneOne {__version__}  |  page {doc.page}")

def clone_results_csv(clone_results):
    sio=StringIO()
    fields=["Clone","Reads","Mean identity %","Insert coverage %","5' junction coverage %",
            "3' junction coverage %","Confirmed changes","Conflicts","Result"]
    w=csv.DictWriter(sio,fieldnames=fields)
    w.writeheader()
    for r in clone_results:
        w.writerow({k:r[k] for k in fields})
    return sio.getvalue()

def build_cloneone_pdf(project_name,reference_name,reference_length,insert_start,insert_end,
                       clone_results,notes=None,mutation_rows=None):
    buf=BytesIO()
    doc=SimpleDocTemplate(
        buf,pagesize=A4,
        leftMargin=18*mm,rightMargin=18*mm,
        topMargin=36*mm,bottomMargin=18*mm
    )
    styles=getSampleStyleSheet()
    title=ParagraphStyle("title",parent=styles["Title"],fontName="Helvetica-Bold",
                         fontSize=18,textColor=BRAND_DARK,alignment=TA_CENTER,spaceAfter=10)
    h2=ParagraphStyle("h2",parent=styles["Heading2"],fontName="Helvetica-Bold",
                      fontSize=12,textColor=BRAND_DARK,spaceBefore=8,spaceAfter=6)
    body=ParagraphStyle("body",parent=styles["BodyText"],fontSize=9.2,leading=12)

    story=[
        Paragraph("Clone Verification Report",title),
        Spacer(1,2*mm),
    ]

    meta=[
        ["Project",project_name or "Untitled"],
        ["Reference",reference_name or "Expected construct"],
        ["Reference length",f"{reference_length:,} bp"],
        ["Insert region",f"{insert_start+1:,}-{insert_end:,}"],
        ["CloneOne version",__version__],
    ]
    mt=Table(meta,colWidths=[42*mm,120*mm])
    mt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(0,-1),colors.HexColor("#F2F6FA")),
        ("TEXTCOLOR",(0,0),(0,-1),BRAND_DARK),
        ("FONTNAME",(0,0),(0,-1),"Helvetica-Bold"),
        ("FONTNAME",(1,0),(1,-1),"Helvetica"),
        ("FONTSIZE",(0,0),(-1,-1),9),
        ("GRID",(0,0),(-1,-1),0.4,colors.HexColor("#D9E2EA")),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
        ("LEFTPADDING",(0,0),(-1,-1),5),
        ("RIGHTPADDING",(0,0),(-1,-1),5),
        ("TOPPADDING",(0,0),(-1,-1),5),
        ("BOTTOMPADDING",(0,0),(-1,-1),5),
    ]))
    story += [mt,Spacer(1,6*mm)]

    counts={"PASS":0,"WARNING":0,"FAIL":0}  # nosec B105 - report status counters
    for r in clone_results:
        counts[r["Result"]]=counts.get(r["Result"],0)+1
    story += [
        Paragraph("Summary",h2),
        Paragraph(
            f"<b>{counts.get('PASS',0)}</b> PASS &nbsp;&nbsp; "
            f"<b>{counts.get('WARNING',0)}</b> WARNING &nbsp;&nbsp; "
            f"<b>{counts.get('FAIL',0)}</b> FAIL &nbsp;&nbsp; "
            f"({len(clone_results)} clone group(s))",body
        ),
        Spacer(1,4*mm)
    ]

    data=[["Clone","Reads","Identity","Insert","5' junction","3' junction","Changes","Conflicts","Result"]]
    for r in clone_results:
        # Looked up outside the f-strings: Python 3.11 allows no backslash in one.
        five_prime=r["5' junction coverage %"]
        three_prime=r["3' junction coverage %"]
        data.append([
            r["Clone"],str(r["Reads"]),f'{r["Mean identity %"]:.2f}%',
            f'{r["Insert coverage %"]:.1f}%',f'{five_prime:.1f}%',
            f'{three_prime:.1f}%',str(r["Confirmed changes"]),
            str(r["Conflicts"]),r["Result"]
        ])
    col_widths=[29*mm,12*mm,18*mm,18*mm,20*mm,20*mm,16*mm,15*mm,18*mm]
    t=Table(data,colWidths=col_widths,repeatRows=1)
    ts=[
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),
        ("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),
        ("FONTNAME",(0,1),(-1,-1),"Helvetica"),
        ("FONTSIZE",(0,0),(-1,-1),7.4),
        ("GRID",(0,0),(-1,-1),0.35,colors.HexColor("#D9E2EA")),
        ("ALIGN",(1,0),(-1,-1),"CENTER"),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
        ("TOPPADDING",(0,0),(-1,-1),4),
        ("BOTTOMPADDING",(0,0),(-1,-1),4),
    ]
    for row,r in enumerate(clone_results,start=1):
        bg=PASS if r["Result"]=="PASS" else FAIL if r["Result"]=="FAIL" else WARN
        ts.append(("BACKGROUND",(8,row),(8,row),bg))
        ts.append(("FONTNAME",(8,row),(8,row),"Helvetica-Bold"))
    t.setStyle(TableStyle(ts))
    story += [Paragraph("Clone-level results",h2),t,Spacer(1,6*mm)]

    # Details per clone with confirmed/conflicting positions.
    story.append(Paragraph("Variant and conflict details",h2))
    any_details=False
    for r in clone_results:
        details=r.get("_conflicts",[])
        if not details:
            continue
        any_details=True
        story.append(Paragraph(f"<b>{r['Clone']}</b> - {r['Result']}",body))
        rows=[["Position","Ref","Consensus","Support","Depth","Status"]]
        for d in details[:40]:
            rows.append([
                str(d["position"]),d["reference"],d["consensus"],str(d["support"]),
                str(d["depth"]),d["status"]
            ])
        dt=Table(rows,colWidths=[22*mm,18*mm,25*mm,20*mm,20*mm,30*mm])
        dt.setStyle(TableStyle([
            ("BACKGROUND",(0,0),(-1,0),colors.HexColor("#EEF3F7")),
            ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),
            ("FONTSIZE",(0,0),(-1,-1),8),
            ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),
            ("ALIGN",(0,0),(-1,-1),"CENTER"),
            ("TOPPADDING",(0,0),(-1,-1),3),
            ("BOTTOMPADDING",(0,0),(-1,-1),3),
        ]))
        story += [dt,Spacer(1,4*mm)]
    if not any_details:
        story.append(Paragraph("No confirmed differences or read conflicts were detected.",body))

    if mutation_rows:
        story += [Spacer(1,4*mm),Paragraph("Mutation consequence summary",h2)]
        mdata=[["DNA pos.","DNA change","Class","Consequence","Protein","Priority"]]
        for m in mutation_rows[:80]:
            mdata.append([
                str(m.get("DNA position","")),
                str(m.get("DNA change","")),
                str(m.get("DNA class","")),
                str(m.get("Consequence","")),
                str(m.get("Protein","")),
                str(m.get("Review priority","")),
            ])
        mt=Table(mdata,colWidths=[18*mm,27*mm,24*mm,35*mm,35*mm,22*mm],repeatRows=1)
        mts=[
            ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),
            ("TEXTCOLOR",(0,0),(-1,0),colors.white),
            ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),
            ("FONTSIZE",(0,0),(-1,-1),7.4),
            ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),
            ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
            ("ALIGN",(0,0),(-1,-1),"CENTER"),
            ("TOPPADDING",(0,0),(-1,-1),4),
            ("BOTTOMPADDING",(0,0),(-1,-1),4),
        ]
        for row,m in enumerate(mutation_rows[:80],start=1):
            pr=str(m.get("Review priority",""))
            bg=PASS if pr=="LOW" else WARN if pr=="REVIEW" else FAIL
            mts.append(("BACKGROUND",(5,row),(5,row),bg))
        mt.setStyle(TableStyle(mts))
        story.append(mt)

    if notes:
        story += [Spacer(1,4*mm),Paragraph("Notes",h2),Paragraph(notes,body)]

    doc.build(story,onFirstPage=_header_footer,onLaterPages=_header_footer)
    return buf.getvalue()
