from __future__ import annotations

from collections.abc import Iterable
from copy import deepcopy
from difflib import SequenceMatcher
import hashlib
import io
import json
import re

from Bio.Seq import Seq

from visualization import _centered_stroke_box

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


def six_frame_translations(sequence: str, genetic_code: int = 1) -> dict[str, str]:
    seq = normalize_strict_dna(sequence)
    rc = str(Seq(seq).reverse_complement())
    out: dict[str, str] = {}
    for frame in range(3):
        f = seq[frame:]
        f = f[: len(f) - (len(f) % 3)]
        out[f"+{frame + 1}"] = str(Seq(f).translate(table=genetic_code)) if f else ""
        r = rc[frame:]
        r = r[: len(r) - (len(r) % 3)]
        out[f"-{frame + 1}"] = str(Seq(r).translate(table=genetic_code)) if r else ""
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
    features = deepcopy(record.get("features") or [])
    topology = str(record.get("topology") or "linear").lower()
    source_sequence=str(record.get('sequence') or seq).upper()
    result=ConstructResult(
        True,
        "Sequence loaded for final annotation and review.",
        sequence=source_sequence,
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
    return apply_review_sequence(prepare_review_construct(result),seq) if seq!=source_sequence else result



def apply_review_edit(cr: ConstructResult, start: int, end: int, replacement: str, *, ambiguous_span=None) -> ConstructResult:
    replacement = normalize_strict_dna(replacement) if replacement else ""
    start,end=int(start),int(end)
    if not 0 <= start <= end <= len(cr.sequence):
        raise ValueError('Edit coordinates must lie within the current construct.')
    seq=cr.sequence[:start]+replacement+cr.sequence[end:]
    if not seq:raise ValueError('The complete construct cannot be deleted.')
    if seq==cr.sequence:return deepcopy(cr)
    metadata=deepcopy(cr.metadata or {})
    mapped=remap_features_for_replacement(cr.features or [],start,end,len(replacement),review=True,ambiguous_span=ambiguous_span)
    for original,feature in zip(cr.features or [],mapped):
        parts=original.get('parts') or [original]
        if str(original.get('type','')).lower()=='source' and len(parts)==1 and parts[0].get('start')==0 and parts[0].get('end')==len(cr.sequence):
            # The record-wide source describes the complete construct, including
            # edits at its ends. A source local to an inserted fragment does not.
            feature.clear();feature.update(deepcopy(original))
            part=deepcopy(parts[0]);part.update(start=0,end=len(seq))
            feature.update(start=0,end=len(seq),parts=[part])
            feature.pop('location',None)
    features=[f for f in mapped if f.get('review_status')!='unmapped']
    metadata.setdefault('review_unmapped_features',[]).extend(f for f in mapped if f.get('review_status')=='unmapped')
    lj,rj=None,None
    if cr.left_junction is not None and cr.right_junction is not None:
        boundary=remap_features_for_replacement([{'start':cr.left_junction,'end':cr.right_junction}],start,end,len(replacement),review=True,ambiguous_span=ambiguous_span)[0]
        if boundary.get('review_status')!='unmapped':lj,rj=boundary['start'],boundary['end']
        else:metadata['review_junction_warning']=boundary['review_note']
    for key in ('payload_location','validation_findings','result_fingerprint','final_sha256'):
        if key in metadata:metadata.setdefault('review_original_validation',{}).setdefault(key,metadata.pop(key))
    metadata['review_revision']=int(metadata.get('review_revision',0))+1
    metadata.setdefault('review_edits',[]).append({'start_0b':start,'end_0b':end,'replacement_length':len(replacement),'previous_length':len(cr.sequence),'length':len(seq),'ambiguous_span':ambiguous_span})
    metadata['final_sha256']=hashlib.sha256(seq.encode()).hexdigest()
    return ConstructResult(
        True,"Final-review DNA edited.",seq,seq[lj:rj] if lj is not None else '',lj,rj,
        list(cr.notes or [])+[f"Edited boundaries {start}–{end}; {len(replacement)} replacement bases."],features,metadata,
    )


def apply_review_sequence(cr: ConstructResult, edited: str) -> ConstructResult:
    """Apply a full-editor change through the existing interval remapper.

    Small differences use bounded local alignment; large rewritten intervals
    are treated conservatively as replacements. Repeat-boundary ambiguity is
    retained explicitly, rather than choosing a confident feature position.
    """
    new=normalize_strict_dna(edited);old=cr.sequence
    if new==old:return deepcopy(cr)
    start=0
    while start<min(len(old),len(new)) and old[start]==new[start]:start+=1
    tail=0
    while tail<min(len(old),len(new))-start and old[-1-tail]==new[-1-tail]:tail+=1
    old_end=len(old)-tail;new_end=len(new)-tail
    a,b=old[start:old_end],new[start:new_end]
    if a and b and len(a)*len(b)<=1_000_000:
        edits=[(start+i,start+j,b[k:l]) for tag,i,j,k,l in SequenceMatcher(None,a,b,autojunk=False).get_opcodes() if tag!='equal']
    else:edits=[(start,old_end,b)]
    result=deepcopy(cr)
    for s,e,replacement in reversed(edits):
        ambiguity=None
        if (s==e) != (not replacement):
            left=s;segment=replacement if s==e else old[s:e]
            while left>0 and segment and old[left-1]==segment[-1]:
                segment=segment[-1]+segment[:-1];left-=1
            if left<s:ambiguity=(left,e if not replacement else s)
        result=apply_review_edit(result,s,e,replacement,ambiguous_span=ambiguity)
    assert result.sequence==new
    return result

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
    from cloneone.services.sequence_io import sequence_metadata
    metadata=sequence_metadata(record)
    if metadata["gene_name"]:
        return metadata["gene_name"]
    generic={"", "sequence", "record", "unknown", "<unknown>", ".", "pasted_sequence"}
    named_features = [f for f in record.get("features") or []
                      if str(f.get("type", "")).lower() in {"cds", "gene", "misc_feature"}]
    for feature in named_features if len(named_features) == 1 else []:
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
    from cloneone.services.feature_coordinates import map_insert_features
    location=(cr.metadata or {}).get('payload_location')
    if location and location.get('strand') in (-1,1):
        size=location['end']-location['start']
        f={'type':'misc_feature','label':name or 'GOI','start':0,'end':size,'strand':1,
           'qualifiers':{'note':['GOI payload located by a unique exact sequence match; coding role requires CDS metadata.']},'cloneone_goi':True}
        return map_insert_features([f],location['start'],size,len(cr.sequence),strand=location['strand'])[0]
    if (cr.metadata or {}).get('goi_source_name') or (cr.metadata or {}).get('review_edits'):
        return None
    if cr.left_junction is None or cr.right_junction is None:
        return None
    start=int(cr.left_junction); end=int(cr.right_junction)
    if not (0 <= start < end <= len(cr.sequence)):
        return None
    label=(name or "GOI").strip() or "GOI"
    # The GOI is on whichever strand the ligation put it on. Cloning into a
    # vector whose cassette runs against its own numbering, as pET-26b(+)'s
    # does, leaves the gene on the lower strand, and saying otherwise would
    # annotate the wrong strand of a correct molecule.
    strand=-1 if int((cr.metadata or {}).get('insert_strand') or 1)==-1 else 1
    return {
        "type":"misc_feature", "start":start, "end":end, "strand":strand, "label":label,
        "parts":[{"start":start,"end":end,"strand":strand}],
        "qualifiers":{
            "label":[label],
            "note":["GOI region derived from CloneOne ligation boundaries. CDS identity and genetic code were not supplied; add a known CDS annotation to establish coding integrity."],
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


def payload_document_from_record(record: dict, name: str, sequence: str | None = None):
    """Project selected GenBank CDS metadata through its actual extraction map."""
    from cloneone.core.contracts import SequenceDocument, MoleculeType
    from cloneone.services.feature_coordinates import extract_feature, feature_parts, remap_location_qualifiers
    source=str(record.get('sequence') or '').upper()
    selected=record.get('selected_feature')
    expected=str(record.get('selected_sequence') or source).upper()
    actual=str(sequence if sequence is not None else expected).upper()
    features=[];warnings=[]
    if actual!=expected:
        warnings.append('The cloning input differs from its annotated source. Source coordinates were not copied.')
    elif selected:
        extracted,source_map=extract_feature(source,selected)
        if extracted!=actual:
            warnings.append('The selected CDS does not extract to the cloned input; metadata mapping is unresolved.')
        else:
            index={coordinate:i for i,coordinate in enumerate(source_map)}
            selected_strand=feature_parts(selected,len(source))[0]['strand']
            for feature in record.get('features') or []:
                parts=feature_parts(feature,len(source),require_strand=False)
                if not all(all(i in index for i in range(p['start'],p['end'])) for p in parts):continue
                mapped=[]
                for part in parts:
                    coords=[index[i] for i in range(part['start'],part['end'])]
                    if sorted(coords)!=list(range(min(coords),max(coords)+1)):
                        warnings.append(f"Subfeature {feature.get('label','feature')} crosses excluded source bases.");mapped=[];break
                    ps=part['strand']*selected_strand if part['strand'] in (-1,1) else None
                    fuzzy={k:part[k] for k in ('start_fuzzy','end_fuzzy') if part.get(k)}
                    if selected_strand==-1:
                        mirror={'BeforePosition':'AfterPosition','AfterPosition':'BeforePosition'}
                        fuzzy={new:mirror.get(part[old],part[old]) for old,new in
                               (('end_fuzzy','start_fuzzy'),('start_fuzzy','end_fuzzy')) if part.get(old)}
                    mapped.append(dict(start=min(coords),end=max(coords)+1,strand=ps,**fuzzy))
                if not mapped:continue
                f=deepcopy(feature);f.pop('location',None)
                f.update(parts=mapped,start=min(p['start'] for p in mapped),end=max(p['end'] for p in mapped),strand=mapped[0]['strand'])
                remap_location_qualifiers(f,index.get)
                if feature==selected:f['cloneone_goi']=True
                features.append(f)
    else:features=deepcopy(record.get('features') or [])
    document=SequenceDocument(name,actual,MoleculeType.DNA,features=features,
        annotations=deepcopy(record.get('annotations') or {}),description=str(record.get('description') or ''),dbxrefs=list(record.get('dbxrefs') or []))
    document.annotations['cloning_metadata_warnings']=warnings
    return document


def prepare_review_construct(cr: ConstructResult) -> ConstructResult:
    """Initialize stable review identities once; retain explicitly missing GOI evidence."""
    from cloneone.services.feature_coordinates import feature_parts
    out=deepcopy(cr);out.metadata=deepcopy(out.metadata or {})
    if out.metadata.get('review_initialized'):return out
    out.features=deepcopy(out.features or [])
    payload=[f for f in out.features if f.get('cloneone_payload_feature') and str(f.get('type','')).lower()=='cds']
    marked=[f for f in out.features if f.get('cloneone_goi')]
    if not marked and len(payload)==1:
        payload[0]['cloneone_goi']=True;marked=payload
    if not marked and out.metadata.get('review_kind')!='rna':
        goi=goi_annotation_feature(out,str(out.metadata.get('goi_name') or 'GOI'))
        if goi:
            same=[f for f in out.features if f.get('start')==goi['start'] and f.get('end')==goi['end'] and str(f.get('type','')).lower()=='cds']
            if len(same)==1:same[0]['cloneone_goi']=True
            else:goi['cloneone_goi']=True;out.features.append(goi)
    valid=[]
    for i,f in enumerate(out.features):
        f.setdefault('review_id',f'review_feature_{i}')
        try:feature_parts(f,len(out.sequence),require_strand=False)
        except (ValueError,KeyError,TypeError) as exc:
            f['review_status']='unmapped';f['review_note']=str(exc)
            f['review_original_location']=deepcopy(f.get('parts') or [dict(start=f.get('start'),end=f.get('end'),strand=f.get('strand'))])
            for key in ('start','end','parts','location'):f.pop(key,None)
            out.metadata.setdefault('review_unmapped_features',[]).append(f)
        else:valid.append(f)
    out.features=valid
    out.metadata['review_initialized']=True
    out.metadata.setdefault('review_revision',0)
    return out


def review_identity(cr: ConstructResult) -> str:
    return hashlib.sha256(json.dumps([cr.sequence,cr.features,cr.metadata],sort_keys=True,default=str).encode()).hexdigest()


def goi_validation(cr: ConstructResult, feature: dict, frame='+1', genetic_code=1) -> dict:
    """Separate CDS phase/integrity from the chosen whole-vector display frame."""
    from Bio.Data import CodonTable
    from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds, qualifier_values
    from cloneone.services.feature_coordinates import feature_parts
    result={'name':str(feature.get('label') or 'GOI'),'status':'UNVERIFIED','selected_frame':frame}
    try:
        if feature.get('review_qualifier_warning'):raise ValueError(feature['review_qualifier_warning'])
        f=deepcopy(feature)
        if not qualifier_values(f,'transl_table'):f.setdefault('qualifiers',{})['transl_table']=[str(genetic_code)]
        candidate=annotated_cds(cr.sequence,f)
        protein,details=translate_annotated_cds(candidate)
        positions=candidate['source_coordinates_0b'];parts=feature_parts(f,len(cr.sequence))
        strand=parts[0]['strand'];first=positions[0]
        oriented_start=first if strand==1 else len(cr.sequence)-1-first
        actual_frame=('+' if strand==1 else '-')+str(oriented_start%3+1)
        internal=[i+1 for i,aa in enumerate(protein[:-1] if protein.endswith('*') else protein) if aa=='*']
        table=CodonTable.unambiguous_dna_by_id[details['genetic_code']]
        dna=candidate['sequence'];whole=len(dna)%3==0
        start_ok=dna[:3] in table.start_codons;stop_ok=dna[-3:] in table.stop_codons and whole
        exact_coordinates=not candidate['partial']
        coding=str(f.get('type','')).lower()=='cds'
        result.update(start_1b=first+1,end_1b=positions[-1]+1,strand=strand,frame=actual_frame,
            parts=parts,codon_start=candidate['codon_start'],translation_table=details['genetic_code'],
            length=len(dna),protein=protein,coding_dna=dna,in_frame_length=whole,
            selected_frame_matches=frame==actual_frame,internal_stops_1b=internal,
            valid_start=start_ok,terminal_stop=stop_ok,partial=candidate['partial'],
            translation_check=details['translation_check'],joined=len(parts)>1,
            status=('PASS' if whole and not internal and start_ok and stop_ok else 'FAIL') if coding and exact_coordinates and not candidate['pseudo'] else 'UNVERIFIED')
        oriented=cr.sequence if strand==1 else str(Seq(cr.sequence).reverse_complement())
        circular=str((cr.metadata or {}).get('topology'))=='circular'
        junctions=[]
        # Translate genomic context in the GOI phase; joined CDS has no single global frame.
        if len(parts)==1:
            for label,boundary in [('5-prime',oriented_start),('3-prime',oriented_start+len(dna))]:
                lo=boundary-18;lo+=((oriented_start-lo)%3)
                hi=boundary+18
                codons=[]
                for p in range(lo,hi-2,3):
                    if not circular and (p<0 or p+3>len(oriented)):continue
                    codon=''.join(oriented[(p+j)%len(oriented)] for j in range(3))
                    coords=[((p+j)%len(oriented)) if strand==1 else len(oriented)-1-((p+j)%len(oriented)) for j in range(3)]
                    codons.append({'codon':codon,'aa':str(Seq(codon).translate(table=details['genetic_code'])),'positions_1b':[i+1 for i in coords]})
                junctions.append({'junction':label,'codons':codons})
        result['junctions']=junctions
        if not coding:result['reason']='The mapped GOI region has no CDS annotation; coding identity remains unverified.'
        if candidate.get('imported_translation'):result['expected_protein']=candidate['imported_translation']
        elif qualifier_values(f,'source_translation'):
            expected=str(qualifier_values(f,'source_translation')[0]).replace(' ','')
            result['translation_check']='PASS' if protein.removesuffix('*')==expected.removesuffix('*') else 'FAIL: differs from source protein'
            result['expected_protein']=expected
    except (ValueError,KeyError,TypeError) as exc:result['reason']=str(exc)
    return result


def final_sequence_exports(cr: ConstructResult, name: str, topology: str, *, translation_sequence: str, acknowledge_review=False, genetic_code=1):
    """Export one explicitly refreshed sequence with its current, valid coordinates."""
    from cloneone.core.contracts import SequenceDocument, MoleculeType
    from cloneone.services.plasmid_mapping import genbank_export
    if translation_sequence!=cr.sequence:raise ValueError('Update Translation for the current edited DNA before exporting.')
    problems=list((cr.metadata or {}).get('review_unmapped_features') or [])
    changed=[f for f in cr.features or [] if f.get('review_status')=='sequence_changed' or f.get('review_qualifier_warning')]
    if (problems or changed) and not acknowledge_review:
        raise ValueError('Review the changed/unmapped annotations before exporting.')
    annotations=deepcopy((cr.metadata or {}).get('source_annotations') or {})
    notes=[str(annotations.get('comment') or ''),f'Final construct sequence SHA256 {hashlib.sha256(cr.sequence.encode()).hexdigest()}.']
    if problems:notes.append('Unmapped annotations excluded from the feature table after explicit review: '+json.dumps(problems,default=str))
    goi_source=(cr.metadata or {}).get('goi_source_metadata')
    if goi_source:notes.append('GOI source provenance: '+json.dumps(goi_source,default=str))
    annotations['comment']='\n'.join(x for x in notes if x)
    features=deepcopy(cr.features or [])
    for f in features:
        qualifiers=f.setdefault('qualifiers',{})
        notes=qualifiers.get('note',[])
        notes=list(notes) if isinstance(notes,(list,tuple)) else [str(notes)]
        if f.get('review_note'):notes.append(f['review_note'])
        if f.get('review_status')=='sequence_changed' and str(f.get('type','')).lower()=='cds':
            check=goi_validation(cr,f,genetic_code=genetic_code)
            if check.get('status')=='PASS':
                qualifiers['translation']=[check['protein'].removesuffix('*')]
                qualifiers.setdefault('transl_table',[str(check['translation_table'])])
                notes.append('Translation recalculated from the reviewed DNA; source protein identity is retained separately and is not reassigned.')
            else:
                qualifiers.pop('translation',None)
                notes.append('Current CDS translation remains unverified; inspect the reviewed DNA and coding annotations.')
        if notes:qualifiers['note']=notes
    doc=SequenceDocument(name,cr.sequence,MoleculeType.DNA,topology=topology,features=features,
        annotations=annotations,description=str((cr.metadata or {}).get('source_description') or name),
        dbxrefs=list((cr.metadata or {}).get('source_dbxrefs') or []))
    identifier=re.sub(r'\s+','_',name.strip()) or 'final_construct'
    fasta=f'>{identifier}\n'+'\n'.join(cr.sequence[i:i+60] for i in range(0,len(cr.sequence),60))+'\n'
    return {'fasta':fasta,'genbank':genbank_export(doc,features,name=name,topology=topology)}


def annotated_plasmid_svg(
    sequence_length: int,
    features: list[dict] | None,
    title: str = "Final cloned vector",
) -> str:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_svg

    return plasmid_svg(
        sequence_length,
        features=features,
        title=title,
        size=620,
        width=760,
        height=620,
    )


def annotated_plasmid_raster(
    sequence_length: int,
    features: list[dict] | None,
    title: str,
    fmt: str = "PNG",
    dpi: int = 300,
) -> bytes:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_raster

    return plasmid_raster(
        sequence_length,
        features=features,
        title=title,
        width=760,
        height=620,
        dpi=dpi,
        fmt=fmt,
    )


def annotated_plasmid_pdf(
    sequence_length: int,
    features: list[dict] | None,
    title: str,
) -> bytes:
    """Compatibility entry point for CloneOne's canonical plasmid renderer."""
    from visualization import plasmid_pdf

    return plasmid_pdf(
        sequence_length,
        features=features,
        title=title,
        width=760,
        height=620,
    )
