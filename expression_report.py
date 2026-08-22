
from __future__ import annotations
from io import BytesIO
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.units import mm
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

from cloneone import __version__

BRAND_BLUE=colors.HexColor("#1565C0")
BRAND_CYAN=colors.HexColor("#00A6D6")
BRAND_DARK=colors.HexColor("#12355B")
WARN=colors.HexColor("#FFF8E1")
GOOD=colors.HexColor("#E8F5E9")

def _logo(canvas,x,y,scale=.72):
    canvas.saveState()
    canvas.setLineWidth(2*scale)
    canvas.setStrokeColor(BRAND_BLUE);canvas.ellipse(x,y,x+28*scale,y+14*scale)
    canvas.setStrokeColor(BRAND_CYAN);canvas.ellipse(x,y+10*scale,x+28*scale,y+24*scale)
    canvas.setFillColor(BRAND_CYAN);canvas.circle(x+14*scale,y+12*scale,2.5*scale,fill=1,stroke=0)
    canvas.setFillColor(BRAND_DARK);canvas.setFont("Helvetica-Bold",18*scale);canvas.drawString(x+36*scale,y+8*scale,"Clone")
    canvas.setFillColor(BRAND_CYAN);canvas.drawString(x+84*scale,y+8*scale,"One")
    canvas.restoreState()

def _hf(canvas,doc):
    w,h=A4
    _logo(canvas,18*mm,h-25*mm)
    canvas.setStrokeColor(colors.HexColor("#DDE5ED"))
    canvas.line(18*mm,h-30*mm,w-18*mm,h-30*mm)
    canvas.setFont("Helvetica",8);canvas.setFillColor(colors.HexColor("#78909C"))
    canvas.drawRightString(w-18*mm,10*mm,f"CloneOne {__version__} | page {doc.page}")

def build_expression_pdf(project_name, host, optimization, assessment, buffer_rows, tag="None"):
    buf=BytesIO()
    doc=SimpleDocTemplate(buf,pagesize=A4,leftMargin=18*mm,rightMargin=18*mm,topMargin=36*mm,bottomMargin=18*mm)
    styles=getSampleStyleSheet()
    title=ParagraphStyle("title",parent=styles["Title"],fontSize=18,textColor=BRAND_DARK,alignment=TA_CENTER)
    h2=ParagraphStyle("h2",parent=styles["Heading2"],fontSize=12,textColor=BRAND_DARK,spaceBefore=8,spaceAfter=6)
    body=ParagraphStyle("body",parent=styles["BodyText"],fontSize=9.2,leading=12)

    story=[Paragraph("Expression Design Report",title),Spacer(1,4*mm)]

    meta=[
        ["Project",project_name or "Untitled"],
        ["Target host",host],
        ["Original CDS",f"{len(optimization.original):,} bp"],
        ["Protein",f"{len(optimization.protein.replace('*','')):,} aa"],
        ["CloneOne version",__version__],
    ]
    t=Table(meta,colWidths=[45*mm,115*mm])
    t.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(0,-1),colors.HexColor("#F2F6FA")),
        ("FONTNAME",(0,0),(0,-1),"Helvetica-Bold"),
        ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),
        ("FONTSIZE",(0,0),(-1,-1),9),
        ("VALIGN",(0,0),(-1,-1),"MIDDLE"),
        ("TOPPADDING",(0,0),(-1,-1),5),("BOTTOMPADDING",(0,0),(-1,-1),5)
    ]))
    story += [t,Spacer(1,5*mm)]

    story.append(Paragraph("Codon optimization",h2))
    rows=[
        ["Metric","Original","Optimized"],
        ["GC %",f"{optimization.original_gc:.1f}",f"{optimization.optimized_gc:.1f}"],
        ["Preferred-codon fraction",f"{100*optimization.original_preferred_fraction:.1f}%",f"{100*optimization.optimized_preferred_fraction:.1f}%"],
        ["Changed codons","—",f"{optimization.changed_codons}/{optimization.total_codons}"],
        ["Protein sequence","Reference","UNCHANGED" if optimization.protein_unchanged else "CHANGED"],
    ]
    ct=Table(rows,colWidths=[65*mm,45*mm,50*mm])
    style=[
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),("FONTSIZE",(0,0),(-1,-1),8.5),
        ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),
        ("ALIGN",(1,1),(-1,-1),"CENTER"),("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4)
    ]
    ct.setStyle(TableStyle(style))
    story += [ct,Spacer(1,4*mm)]

    props=assessment.get("properties",{})
    story.append(Paragraph("Protein properties",h2))
    prows=[
        ["Property","Value"],
        ["Length",f"{props.get('length_aa',0)} aa"],
        ["Molecular weight",f"{props.get('molecular_weight_kDa',0):.2f} kDa"],
        ["Theoretical pI",f"{props.get('theoretical_pI',0):.2f}"],
        ["GRAVY",f"{props.get('gravy',0):.3f}"],
        ["Instability index",f"{props.get('instability_index',0):.1f}"],
        ["Strong hydrophobic regions",str(len(assessment.get("tm_regions",[])))],
        ["Signal-peptide screen",assessment.get("signal_screen",{}).get("status","")],
    ]
    pt=Table(prows,colWidths=[75*mm,85*mm])
    pt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),("FONTSIZE",(0,0),(-1,-1),8.5),
        ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),
        ("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4)
    ]))
    story += [pt,Spacer(1,4*mm)]

    story.append(Paragraph("Expression assessment",h2))
    rrows=[["Assessment","Level","Note"]]+[[a,b,c] for a,b,c in assessment.get("risks",[])]
    rt=Table(rrows,colWidths=[50*mm,24*mm,86*mm])
    rt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),("FONTSIZE",(0,0),(-1,-1),7.6),
        ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),("VALIGN",(0,0),(-1,-1),"TOP"),
        ("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4)
    ]))
    story += [rt,Spacer(1,4*mm)]

    story.append(Paragraph("Starting purification / buffer guidance",h2))
    brows=[["Parameter","Starting suggestion","Rationale"]]+[[a,b,c] for a,b,c in buffer_rows]
    bt=Table(brows,colWidths=[42*mm,50*mm,68*mm])
    bt.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("FONTNAME",(0,0),(-1,0),"Helvetica-Bold"),("FONTSIZE",(0,0),(-1,-1),7.4),
        ("GRID",(0,0),(-1,-1),0.3,colors.HexColor("#D9E2EA")),("VALIGN",(0,0),(-1,-1),"TOP"),
        ("TOPPADDING",(0,0),(-1,-1),4),("BOTTOMPADDING",(0,0),(-1,-1),4)
    ]))
    story += [bt,Spacer(1,5*mm)]

    story.append(Paragraph(
        f"Scientific scope: CloneOne {__version__} provides sequence-based optimization and expression-design guidance. "
        "Host codon presets, signal-peptide/TM screens, solubility/stability indicators, and buffer suggestions are starting points rather than experimental guarantees.",
        body
    ))

    doc.build(story,onFirstPage=_hf,onLaterPages=_hf)
    return buf.getvalue()
