from __future__ import annotations

from dataclasses import asdict, is_dataclass
from io import BytesIO, StringIO
from zipfile import ZipFile, ZIP_DEFLATED
import csv
import json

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
GRID=colors.HexColor("#D9E2EA")
PALE=colors.HexColor("#F2F6FA")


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


def _text(value):
    if value is None:
        return ""
    return str(value).replace("&","&amp;").replace("<","&lt;").replace(">","&gt;")


def _paragraph_rows(rows, header=False, font_size=7.6):
    body=ParagraphStyle(
        "table-body", fontName="Helvetica", fontSize=font_size, leading=font_size+2,
        textColor=colors.HexColor("#263238"), wordWrap="CJK",
    )
    head=ParagraphStyle(
        "table-head", parent=body, fontName="Helvetica-Bold", textColor=colors.white,
    )
    out=[]
    for ri,row in enumerate(rows):
        sty=head if header and ri==0 else body
        out.append([Paragraph(_text(cell),sty) for cell in row])
    return out


def _styled_table(rows, widths, font_size=7.6, align_numeric=False):
    data=_paragraph_rows(rows,header=True,font_size=font_size)
    table=Table(data,colWidths=widths,repeatRows=1,hAlign="LEFT")
    style=[
        ("BACKGROUND",(0,0),(-1,0),BRAND_DARK),
        ("TEXTCOLOR",(0,0),(-1,0),colors.white),
        ("GRID",(0,0),(-1,-1),0.3,GRID),
        ("VALIGN",(0,0),(-1,-1),"TOP"),
        ("TOPPADDING",(0,0),(-1,-1),4),
        ("BOTTOMPADDING",(0,0),(-1,-1),4),
        ("LEFTPADDING",(0,0),(-1,-1),4),
        ("RIGHTPADDING",(0,0),(-1,-1),4),
    ]
    if align_numeric:
        style.append(("ALIGN",(1,1),(-1,-1),"CENTER"))
    table.setStyle(TableStyle(style))
    return table


def _short_seq(value, limit=42):
    value=str(value or "")
    if len(value)<=limit:
        return value
    return value[:limit]+"…"


def build_expression_pdf(project_name, host, optimization, assessment, buffer_rows, tag="None", design=None, change_rows=None):
    """Build a wrapping-safe expression report PDF.

    Long table cells are Paragraph objects rather than plain strings, preventing the
    text-overlap behavior seen in earlier reports.
    """
    buf=BytesIO()
    doc=SimpleDocTemplate(buf,pagesize=A4,leftMargin=18*mm,rightMargin=18*mm,topMargin=36*mm,bottomMargin=18*mm)
    styles=getSampleStyleSheet()
    title=ParagraphStyle("title",parent=styles["Title"],fontSize=18,textColor=BRAND_DARK,alignment=TA_CENTER)
    h2=ParagraphStyle("h2",parent=styles["Heading2"],fontSize=12,textColor=BRAND_DARK,spaceBefore=8,spaceAfter=6)
    body=ParagraphStyle("body",parent=styles["BodyText"],fontSize=9.0,leading=12)

    story=[Paragraph("Expression Design Report",title),Spacer(1,4*mm)]

    meta=[
        ["Project",project_name or "Untitled"],
        ["Expression host",host],
        ["Designed CDS",f"{len(optimization.original):,} bp"],
        ["Final optimized CDS",f"{len(optimization.optimized):,} bp"],
        ["Protein",f"{len(optimization.protein.replace('*','')):,} aa"],
        ["CloneOne version",__version__],
    ]
    identity=assessment.get('preflight',{}).get('input_identity',{})
    if identity.get('display_name'): meta.insert(1,['Gene / CDS',identity['display_name']])
    if identity.get('organism'): meta.insert(2,['Organism',identity['organism']])
    meta_data=[]
    cell=ParagraphStyle("meta",fontName="Helvetica",fontSize=8.5,leading=10.5,wordWrap="CJK")
    key=ParagraphStyle("meta-key",parent=cell,fontName="Helvetica-Bold")
    for k,v in meta:
        meta_data.append([Paragraph(_text(k),key),Paragraph(_text(v),cell)])
    t=Table(meta_data,colWidths=[45*mm,115*mm])
    t.setStyle(TableStyle([
        ("BACKGROUND",(0,0),(0,-1),PALE),("GRID",(0,0),(-1,-1),0.3,GRID),
        ("VALIGN",(0,0),(-1,-1),"TOP"),("TOPPADDING",(0,0),(-1,-1),5),("BOTTOMPADDING",(0,0),(-1,-1),5),
    ]))
    story += [t,Spacer(1,5*mm)]

    story.append(Paragraph("Codon optimization summary",h2))
    rows=[
        ["Metric","Before optimization","Final"],
        ["GC content",f"{optimization.original_gc:.1f}%",f"{optimization.optimized_gc:.1f}%"],
        ["Preferred-codon match",f"{100*optimization.original_preferred_fraction:.1f}%" if getattr(optimization,"preference_available",True) else "Not calculated",f"{100*optimization.optimized_preferred_fraction:.1f}%" if getattr(optimization,"preference_available",True) else "Not calculated"],
        ["Changed codons","—",f"{optimization.changed_codons}/{optimization.total_codons}"],
        ["Designed protein sequence","Reference","UNCHANGED" if optimization.protein_unchanged else "CHANGED"],
    ]
    story += [_styled_table(rows,[63*mm,48*mm,49*mm],8.0,True),Spacer(1,4*mm)]

    if change_rows:
        story.append(Paragraph("Construct modification record",h2))
        crows=[["Position","Before","After","Change","Reason"]]
        for row in change_rows:
            crows.append([
                row.get("Position",""), _short_seq(row.get("Original","")), _short_seq(row.get("Final","")),
                row.get("Category",""), row.get("Reason",""),
            ])
        story += [_styled_table(crows,[18*mm,27*mm,27*mm,34*mm,54*mm],6.8),Spacer(1,4*mm)]
        story.append(Paragraph("Full untruncated sequence records are included in the ZIP package FASTA/CSV files.",body))
        story.append(Spacer(1,2*mm))

    props=assessment.get("properties",{})
    story.append(Paragraph("Protein expression profile",h2))
    prows=[
        ["Property","Value"],
        ["Protein length",f"{props.get('length_aa',0)} aa"],
        ["Molecular weight",f"{props.get('molecular_weight_kDa',0):.2f} kDa"],
        ["Theoretical isoelectric point (pI)",f"{props.get('theoretical_pI',0):.2f}"],
        ["Grand average of hydropathy (GRAVY)",f"{props.get('gravy',0):.3f}"],
        ["Instability index",f"{props.get('instability_index',0):.1f}"],
    ]
    story += [_styled_table(prows,[92*mm,68*mm],8.0),Spacer(1,4*mm)]

    story.append(Paragraph("Sequence-based expression checks",h2))
    rrows=[["Check","Level","Interpretation"]]+[[a,b,c] for a,b,c in assessment.get("risks",[])]
    story += [_styled_table(rrows,[45*mm,22*mm,93*mm],7.2),Spacer(1,4*mm)]
    if assessment.get('recipient_analysis'):
        story.append(Paragraph('Selected recipient: sequence and processing review',h2))
        for row in assessment['recipient_analysis']:
            story.append(Paragraph(_text(row['Finding']+' '+row['Action']),body))
            story.append(Spacer(1,2*mm))
    if assessment.get('recipient',{}).get('explanation'):
        story.append(Paragraph(_text(assessment['recipient']['explanation']),body))

    if buffer_rows:
        story.append(Paragraph("Optional starting purification / buffer guide",h2))
        brows=[["Parameter","Starting suggestion","Rationale"]]+[[a,b,c] for a,b,c in buffer_rows]
        story += [_styled_table(brows,[38*mm,48*mm,74*mm],7.0),Spacer(1,5*mm)]

    story.append(Paragraph(
        f"Scientific scope: CloneOne {__version__} provides sequence-based design and screening guidance. "
        "Host codon preferences and protein-expression indicators are heuristic starting points and should be validated for the selected construct and expression system.",
        body
    ))

    doc.build(story,onFirstPage=_hf,onLaterPages=_hf)
    return buf.getvalue()


def _csv_bytes(rows, fieldnames):
    out=StringIO()
    writer=csv.DictWriter(out,fieldnames=fieldnames,extrasaction="ignore")
    writer.writeheader()
    for row in rows or []:
        writer.writerow(row)
    return out.getvalue().encode("utf-8")


def _simple_csv_bytes(rows, headers):
    out=StringIO()
    writer=csv.writer(out)
    writer.writerow(headers)
    writer.writerows(rows or [])
    return out.getvalue().encode("utf-8")


def _jsonable(value):
    if is_dataclass(value):
        return {k:_jsonable(v) for k,v in asdict(value).items()}
    if isinstance(value,dict):
        return {str(k):_jsonable(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):
        return [_jsonable(v) for v in value]
    return value


def build_expression_package(project_name, original_target, host, design, optimization, assessment, buffer_rows, change_rows):
    """Create one uniform expression-design ZIP export."""
    pdf=build_expression_pdf(
        project_name, host, optimization, assessment, buffer_rows,
        design=design, change_rows=change_rows,
    )
    protein=optimization.protein.replace("*","")
    identity=assessment.get('preflight',{}).get('input_identity',{})
    gene='_'.join(str(identity.get('display_name') or 'CloneOne').split())
    organism=' '.join(str(identity.get('organism') or '').split())
    source=f' [organism={organism}]' if organism else ''
    dna_fasta=(
        f">{gene}_original_target_CDS{source}\n{original_target}\n"
        f">{gene}_designed_CDS_before_optimization{source}\n{design.preoptimization_cds}\n"
        f">{gene}_final_optimized_CDS{source}\n{optimization.optimized}\n"
    )
    protein_fasta=f">{gene}_final_expression_protein{source}\n{protein}\n"

    summary={
        "tool":"CloneOne",
        "version":__version__,
        "project":project_name or "Untitled",
        "expression_host":host,
        "design":_jsonable(design),
        "optimization":_jsonable(optimization),
        "assessment":_jsonable(assessment),
    }
    fields=["Position","Original","Final","Category","Reason","Protein changed"]

    buf=BytesIO()
    with ZipFile(buf,"w",ZIP_DEFLATED) as z:
        z.writestr("CloneOne_expression_DNA.fasta",dna_fasta)
        z.writestr("CloneOne_expression_protein.fasta",protein_fasta)
        z.writestr("CloneOne_expression_report.pdf",pdf)
        z.writestr("CloneOne_modification_log.csv",_csv_bytes(change_rows,fields))
        z.writestr("CloneOne_expression_summary.json",json.dumps(summary,indent=2))
        if buffer_rows:
            z.writestr(
                "CloneOne_optional_purification_buffer_guide.csv",
                _simple_csv_bytes(buffer_rows,["Parameter","Starting suggestion","Rationale"]),
            )
        z.writestr(
            "README.txt",
            f"CloneOne {__version__} expression-design package.\n"
            "Contains DNA FASTA, protein FASTA, PDF report, modification log, and JSON summary.\n"
            "The purification/buffer guide is optional sequence-based guidance and is included when available.\n",
        )
    return buf.getvalue()
