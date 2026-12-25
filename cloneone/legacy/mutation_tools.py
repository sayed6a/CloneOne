
from __future__ import annotations

from dataclasses import dataclass

from Bio.Seq import Seq

from cloneone.services.codon_translation import translate_codon

AA3 = {
    "A":"Ala","R":"Arg","N":"Asn","D":"Asp","C":"Cys","E":"Glu","Q":"Gln","G":"Gly",
    "H":"His","I":"Ile","L":"Leu","K":"Lys","M":"Met","F":"Phe","P":"Pro","S":"Ser",
    "T":"Thr","W":"Trp","Y":"Tyr","V":"Val","*":"Ter","X":"Xaa"
}

@dataclass
class MutationConsequence:
    dna_position_1based:int
    cds_position_1based:int|None
    reference:str
    observed:str
    dna_class:str
    consequence:str
    codon_number:int|None
    ref_codon:str|None
    alt_codon:str|None
    ref_aa:str|None
    alt_aa:str|None
    protein_notation:str|None
    frame_preserved:bool|None
    premature_stop_distance_aa:int|None
    review_priority:str
    note:str
    ref_context:str=""
    alt_context:str=""
    aa_ref_context:str=""
    aa_alt_context:str=""

def _translate_codon(codon, genetic_code=1):
    """One codon, or "X" for anything that is not three bases.

    The length guard is this module's own: a codon can be short where a CDS
    slice runs past the end of the observed sequence, and a partial codon
    names no amino acid.

    Resolution is delegated to the shared memoised translator rather than
    refused for any base outside ACGT. This module used to return "X" for
    every degenerate codon, which was wrong in two ways at once. It
    contradicted the ``aa_ref_context`` field of the very same record, which
    has always resolved those codons through Biopython -- one record could
    report ``ref_aa="X"`` beside a context string spelling out the residue it
    had just declined to name. Worse, because every degenerate codon collapsed
    to the same "X", two codons that differ in the amino acid they specify
    compared equal: ``GCN`` (Ala in all four readings) against ``GGN`` (Gly in
    all four) was reported as **synonymous** at LOW priority, hiding a real
    substitution in the direction a verification tool must never fail
    silently. Genuinely ambiguous codons such as ``AAN`` still come back "X",
    from Biopython, which is the honest answer for them.
    """
    if len(codon) != 3:
        return "X"
    return translate_codon(codon, genetic_code)

def _priority(consequence):
    if consequence == "synonymous":
        return "LOW"
    if consequence in {"missense","in-frame insertion","in-frame deletion","stop-loss"}:
        return "REVIEW"
    if consequence in {"nonsense","start-loss","frameshift"}:
        return "HIGH"
    return "LOW"

def _context(reference_seq, observed_seq, pos0, radius=9):
    if not reference_seq:
        return "",""
    pos0=max(0,min(pos0,len(reference_seq)-1))
    s=max(0,pos0-radius)
    e=min(len(reference_seq),pos0+radius+1)
    return reference_seq[s:e], observed_seq[s:min(len(observed_seq),e)]

def _coding_sequences(reference_seq, observed_seq, cds_start0, cds_end0, strand):
    ref=reference_seq[cds_start0:cds_end0]
    obs=observed_seq[cds_start0:min(cds_end0,len(observed_seq))]
    if strand == -1:
        ref=str(Seq(ref).reverse_complement())
        obs=str(Seq(obs).reverse_complement())
    return ref,obs

def classify_snv(reference_seq, observed_seq, genomic_pos0, cds_start0, cds_end0, strand=1, genetic_code=1):
    ref_base=reference_seq[genomic_pos0]
    alt_base=observed_seq[genomic_pos0]
    ref_ctx,alt_ctx=_context(reference_seq,observed_seq,genomic_pos0)

    if not (cds_start0 <= genomic_pos0 < cds_end0):
        return MutationConsequence(
            genomic_pos0+1,None,ref_base,alt_base,"substitution","non-coding",
            None,None,None,None,None,None,None,None,"LOW",
            "Variant lies outside the selected CDS.",ref_ctx,alt_ctx,"",""
        )

    cds_ref,cds_alt=_coding_sequences(reference_seq,observed_seq,cds_start0,cds_end0,strand)
    cds_pos0=(cds_end0-1-genomic_pos0) if strand==-1 else (genomic_pos0-cds_start0)
    codon_index=cds_pos0//3
    codon_start=codon_index*3

    ref_codon=cds_ref[codon_start:codon_start+3]
    alt_codon=cds_alt[codon_start:codon_start+3]
    ref_aa=_translate_codon(ref_codon, genetic_code)
    alt_aa=_translate_codon(alt_codon, genetic_code)

    if codon_index == 0 and ref_aa=="M" and alt_aa!="M":
        consequence="start-loss"
    elif ref_aa==alt_aa:
        consequence="synonymous"
    elif ref_aa!="*" and alt_aa=="*":
        consequence="nonsense"
    elif ref_aa=="*" and alt_aa!="*":
        consequence="stop-loss"
    else:
        consequence="missense"

    aa_pos=codon_index+1
    if consequence=="synonymous":
        protein_notation=f"p.{AA3.get(ref_aa,ref_aa)}{aa_pos}="
    elif consequence=="nonsense":
        protein_notation=f"p.{AA3.get(ref_aa,ref_aa)}{aa_pos}Ter"
    elif consequence=="start-loss":
        protein_notation="p.Met1?"
    elif consequence=="stop-loss":
        protein_notation=f"p.Ter{aa_pos}{AA3.get(alt_aa,alt_aa)}ext?"
    else:
        protein_notation=f"p.{AA3.get(ref_aa,ref_aa)}{aa_pos}{AA3.get(alt_aa,alt_aa)}"

    aa_s=max(0,codon_index-2)*3
    aa_e=min(len(cds_ref),(codon_index+3)*3)
    aa_ref_ctx=str(Seq(cds_ref[aa_s:aa_e]).translate(table=genetic_code)) if aa_e-aa_s>=3 else ""
    aa_alt_ctx=str(Seq(cds_alt[aa_s:min(aa_e,len(cds_alt))]).translate(table=genetic_code)) if len(cds_alt[aa_s:min(aa_e,len(cds_alt))])>=3 else ""

    return MutationConsequence(
        genomic_pos0+1,cds_pos0+1,ref_base,alt_base,"substitution",consequence,
        aa_pos,ref_codon,alt_codon,ref_aa,alt_aa,protein_notation,
        True,None,_priority(consequence),
        "Sequence consequence only; no protein-function effect is inferred.",
        ref_ctx,alt_ctx,aa_ref_ctx,aa_alt_ctx
    )

def classify_indel(reference_seq, observed_seq, genomic_pos0, ref_allele, alt_allele,
                   cds_start0, cds_end0, strand=1, genetic_code=1):
    ref="" if ref_allele=="-" else ref_allele
    alt="" if alt_allele=="-" else alt_allele
    delta=len(alt)-len(ref)
    dna_class="insertion" if delta>0 else "deletion"
    ref_ctx,alt_ctx=_context(reference_seq,observed_seq,genomic_pos0)

    if not (cds_start0 <= genomic_pos0 < cds_end0):
        return MutationConsequence(
            genomic_pos0+1,None,ref_allele,alt_allele,dna_class,"non-coding",
            None,None,None,None,None,None,None,None,"LOW",
            "Variant lies outside the selected CDS.",ref_ctx,alt_ctx,"",""
        )

    frame_preserved=(abs(delta)%3==0)
    if frame_preserved:
        consequence="in-frame insertion" if delta>0 else "in-frame deletion"
        note="Reading frame is preserved because the net indel length is a multiple of 3."
    else:
        consequence="frameshift"
        note="Reading frame changes because the net indel length is not a multiple of 3."

    cds_pos0=(cds_end0-1-genomic_pos0) if strand==-1 else (genomic_pos0-cds_start0)
    codon_number=cds_pos0//3+1
    premature=None
    aa_ref_ctx=aa_alt_ctx=""

    try:
        cds_ref,cds_alt=_coding_sequences(reference_seq,observed_seq,cds_start0,cds_end0,strand)
        codon_start=max(0,(cds_pos0//3)*3)
        ref_tail=cds_ref[codon_start:]
        alt_tail=cds_alt[codon_start:]
        ref_tail=ref_tail[:len(ref_tail)-(len(ref_tail)%3)]
        alt_tail=alt_tail[:len(alt_tail)-(len(alt_tail)%3)]
        if ref_tail:
            aa_ref_ctx=str(Seq(ref_tail[:30]).translate(table=genetic_code))
        if alt_tail:
            aa_alt_ctx=str(Seq(alt_tail[:30]).translate(table=genetic_code))
        if consequence=="frameshift" and alt_tail:
            translated=str(Seq(alt_tail).translate(table=genetic_code))
            stop_i=translated.find("*")
            if stop_i>=0:
                premature=stop_i
    except Exception as exc:  # noqa: BLE001 - A missing result must not read as "no premature stop".
        note+=f" Downstream translation could not be computed ({type(exc).__name__}: {exc}), so the premature-stop distance and protein context are unavailable rather than absent."

    if consequence=="frameshift":
        protein_notation=f"p.{codon_number}fs"
    elif consequence=="in-frame insertion":
        protein_notation=f"p.{codon_number}ins"
    else:
        protein_notation=f"p.{codon_number}del"

    return MutationConsequence(
        genomic_pos0+1,cds_pos0+1,ref_allele,alt_allele,dna_class,consequence,
        codon_number,None,None,None,None,protein_notation,
        frame_preserved,premature,_priority(consequence),note,
        ref_ctx,alt_ctx,aa_ref_ctx,aa_alt_ctx
    )

def group_adjacent_variants(variants):
    """
    Group neighboring deletion rows and same-anchor insertion rows from the simple aligner.
    Substitutions remain individual events.
    """
    if not variants:
        return []

    grouped=[]
    i=0
    while i < len(variants):
        v=variants[i]

        if v.type=="substitution":
            grouped.append({"type":"substitution","pos":v.ref_pos_1based,"ref":v.ref,"alt":v.alt})
            i+=1
            continue

        if v.type not in {"insertion","deletion"}:
            i+=1
            continue

        typ=v.type
        pos=v.ref_pos_1based
        refs=[]
        alts=[]
        last_pos=pos
        j=i

        while j < len(variants):
            x=variants[j]
            if x.type!=typ:
                break

            if typ=="deletion":
                if j>i and x.ref_pos_1based != last_pos+1:
                    break
                refs.append(x.ref)
                last_pos=x.ref_pos_1based
            else:
                if j>i and x.ref_pos_1based != pos:
                    break
                alts.append(x.alt)
            j+=1

        grouped.append({
            "type":typ,
            "pos":pos,
            "ref":"".join(refs) if refs else "-",
            "alt":"".join(alts) if alts else "-"
        })
        i=j

    return grouped

def consequences_from_comparison(reference_seq, observed_seq, variants,
                                 cds_start0, cds_end0, strand=1, genetic_code=1):
    out=[]
    for g in group_adjacent_variants(variants):
        pos0=max(0,g["pos"]-1)
        if g["type"]=="substitution":
            if pos0 < len(reference_seq) and pos0 < len(observed_seq):
                out.append(classify_snv(reference_seq,observed_seq,pos0,cds_start0,cds_end0,strand,genetic_code))
        else:
            out.append(classify_indel(reference_seq,observed_seq,pos0,g["ref"],g["alt"],
                                      cds_start0,cds_end0,strand,genetic_code))
    return out

def consequences_to_rows(items):
    rows=[]
    for x in items:
        rows.append({
            "DNA position":x.dna_position_1based,
            "CDS position":x.cds_position_1based,
            "DNA change":f"{x.reference}>{x.observed}" if x.dna_class=="substitution" else f"{x.reference}->{x.observed}",
            "DNA class":x.dna_class,
            "Consequence":x.consequence,
            "Codon":f"{x.ref_codon} -> {x.alt_codon}" if x.ref_codon and x.alt_codon else "",
            "Protein":x.protein_notation or "",
            "Frame":("Preserved" if x.frame_preserved else "Shifted") if x.frame_preserved is not None else "",
            "Premature stop (aa downstream)":x.premature_stop_distance_aa,
            "Review priority":x.review_priority,
            "Note":x.note,
        })
    return rows

def consequence_summary(items):
    counts={}
    for x in items:
        counts[x.consequence]=counts.get(x.consequence,0)+1
    return counts

def mutation_visual_html(item, width=980):
    priority_color={"LOW":"#2E7D32","REVIEW":"#EF6C00","HIGH":"#C62828"}.get(item.review_priority,"#455A64")
    consequence=item.consequence.upper()
    dna_change=f"{item.reference} → {item.observed}"
    codon=f"{item.ref_codon or '—'} → {item.alt_codon or '—'}"
    protein=item.protein_notation or "—"

    return f"""
    <div style='font-family:Arial,sans-serif;border:1px solid #D9E2EA;border-radius:12px;padding:16px 18px;background:#fff;'>
      <div style='display:flex;justify-content:space-between;gap:16px;align-items:center;'>
        <div>
          <div style='font-size:12px;color:#607D8B;'>DNA position {item.dna_position_1based}</div>
          <div style='font-size:22px;font-weight:700;color:#12355B;'>{consequence}</div>
        </div>
        <div style='padding:7px 12px;border-radius:999px;background:{priority_color}18;color:{priority_color};font-weight:700;'>
          {item.review_priority}
        </div>
      </div>
      <div style='display:grid;grid-template-columns:1fr 1fr 1fr;gap:10px;margin-top:14px;'>
        <div style='background:#F6F8FA;border-radius:9px;padding:10px;'>
          <div style='font-size:11px;color:#78909C;'>DNA</div>
          <div style='font-family:monospace;font-size:17px;font-weight:700;'>{dna_change}</div>
        </div>
        <div style='background:#F6F8FA;border-radius:9px;padding:10px;'>
          <div style='font-size:11px;color:#78909C;'>Codon</div>
          <div style='font-family:monospace;font-size:17px;font-weight:700;'>{codon}</div>
        </div>
        <div style='background:#F6F8FA;border-radius:9px;padding:10px;'>
          <div style='font-size:11px;color:#78909C;'>Protein</div>
          <div style='font-family:monospace;font-size:17px;font-weight:700;'>{protein}</div>
        </div>
      </div>
      <div style='display:grid;grid-template-columns:1fr 1fr;gap:10px;margin-top:10px;'>
        <div style='padding:10px;border-left:4px solid #1565C0;background:#F8FBFF;'>
          <div style='font-size:11px;color:#78909C;'>Reference context</div>
          <div style='font-family:monospace;word-break:break-all;'>{item.ref_context}</div>
          <div style='font-family:monospace;color:#455A64;margin-top:3px;'>{item.aa_ref_context}</div>
        </div>
        <div style='padding:10px;border-left:4px solid #00A6D6;background:#F7FDFF;'>
          <div style='font-size:11px;color:#78909C;'>Observed context</div>
          <div style='font-family:monospace;word-break:break-all;'>{item.alt_context}</div>
          <div style='font-family:monospace;color:#455A64;margin-top:3px;'>{item.aa_alt_context}</div>
        </div>
      </div>
      <div style='font-size:12px;color:#607D8B;margin-top:10px;'>{item.note}</div>
    </div>
    """
