"""Shared sequence/feature/architecture checks, separate from expression success."""

import io
import re
from copy import deepcopy

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    SeqFeature,
    SimpleLocation,
)
from Bio.SeqRecord import SeqRecord

from cloneone.core.contracts import EvidenceKind, EvidenceRecord
from cloneone.services.analysis_identity import fingerprint, sequence_sha256
from cloneone.services.feature_coordinates import (
    extract_feature,
    feature_parts,
    map_insert_features,
    sequence_occurrences,
)
from cloneone.services.method_sources import MethodProvenance


def finding(check, status, detail):
    return {'Check':check,'Result':status,'Details':detail}


def finalize_construct(result, payload, *, circular=True):
    """Attach payload subfeatures and checks once, without mutating either input."""
    result=deepcopy(result)
    if not result.success: return result
    hits=sequence_occurrences(result.sequence,payload.sequence,circular=circular)
    checks=[finding('Exact payload copy count','PASS' if len(hits)==1 else 'FAIL',f'{len(hits)} exact both-strand occurrences')]
    metadata=dict(result.metadata or {})
    if len(hits)==1:
        hit=hits[0]
        orientation=hit['strand']
        # The strand the payload is expected on. A construct written in the
        # parent vector's own frame carries the payload on the lower strand
        # whenever the vector's cassette runs against its numbering, as
        # pET-26b(+)'s does; that is the molecule being correct, not wrong, so
        # the check is against the designed strand and not against 'forward'.
        designed=-1 if int((result.metadata or {}).get('insert_strand') or 1)==-1 else 1
        detail=('Relative to supplied coding-strand sequence; palindromes cannot establish orientation.'
                if designed==1 else
                'The design places the payload on the lower strand of the vector\'s own numbering; '
                'orientation is checked against that. Palindromes cannot establish orientation.')
        checks.append(finding('Payload sequence orientation',
                              'PASS' if orientation==designed else 'FAIL' if orientation is not None else 'UNVERIFIED',
                              detail))
        if orientation is not None:
            mapped=map_insert_features(payload.features,hit['start'],payload.length,len(result.sequence),strand=orientation)
            existing=[f for f in result.features or [] if not f.get('cloneone_payload_feature')]
            for feature in mapped: feature['cloneone_payload_feature']=True
            result.features=existing+mapped
        metadata['payload_location']=hit
    metadata.update(payload_sha256=sequence_sha256(payload.sequence),final_sha256=sequence_sha256(result.sequence),
                    validation_findings=checks,topology='circular' if circular else 'linear',
                    result_fingerprint=fingerprint(result.sequence,result.features,payload.sequence,metadata.get('parent_fingerprint')))
    result.metadata=metadata
    return result


def validate_rna_construct(result, cassette, plan=None, *, location_feature=None, intended_known=True):
    if not result or not result.success:
        return [finding('Construct sequence','FAIL',getattr(result,'message','No construct'))]
    circular=(result.metadata or {}).get('topology','circular')=='circular'
    hits=sequence_occurrences(result.sequence,cassette.sequence,circular=circular)
    checks=[finding('Finalized RNA cassette present','PASS' if len(hits)==1 else 'FAIL',f'{len(hits)} exact copies including both-strand matches')] if intended_known else []
    payload_genes=[f for f in result.features or [] if f.get('feature_id')=='rna-cassette-rna_gene']
    location_feature=payload_genes[0] if len(payload_genes)==1 else location_feature
    if location_feature:
        try:
            _,positions=extract_feature(result.sequence,location_feature)
            strand=feature_parts(location_feature,len(result.sequence))[0]['strand']
            start,end=(positions[0],positions[-1]+1) if strand==1 else (positions[-1],positions[0]+1)
            hit=dict(start=start,end=end if end>start else end+len(result.sequence),strand=strand)
        except (ValueError,KeyError,TypeError) as exc:
            # Stopping here drops every remaining check, so say which ones were not run.
            return checks+[finding('RNA location and orientation','UNVERIFIED',
                f'The annotated RNA location could not be resolved ({exc}). Promoter, orientation, '
                'transcription path and RNA sequence preservation were therefore not checked.')]
    elif len(hits)==1:
        hit=hits[0]
    else:return checks+[finding('RNA location and orientation','UNVERIFIED',
        f'The finalized cassette matches the construct {len(hits)} times, so a single RNA location could not be '
        'established. Promoter, orientation, transcription path and RNA sequence preservation were not checked.')]
    strand=hit['strand']; n=len(result.sequence)
    features=result.features or []
    promoters=[f for f in features if str(f.get('type','')).casefold()=='promoter']
    terminators=[f for f in features if str(f.get('type','')).casefold()=='terminator']
    def architecture(items,role):
        if strand is None: return None,finding(role+' orientation','UNVERIFIED','Palindromic cassette; sequence alone cannot establish its orientation.')
        same=[f for f in items if f.get('strand')==strand]
        if not items: return None,finding(role+' orientation','UNVERIFIED',f'No {role.lower()} feature evidence on the final construct.')
        if not same:
            status='FAIL' if all(f.get('strand') in (-1,1) for f in items) else 'UNVERIFIED'
            return None,finding(role+' orientation',status,f'No {role.lower()} annotation is on the cassette transcription strand.')
        def distance(f):
            boundary=int(f['end'] if strand==1 else f['start']) if role=='Promoter' else int(f['start'] if strand==1 else f['end'])
            rna_start=hit['start'] if strand==1 else hit['end']%n
            rna_end=hit['end']%n if strand==1 else hit['start']
            target=rna_start if role=='Promoter' else rna_end
            return ((target-boundary)*strand if role=='Promoter' else (boundary-target)*strand)%n
        if not circular:
            def in_order(f):
                if role=='Promoter': return int(f['end'])<=hit['start'] if strand==1 else int(f['start'])>=hit['end']
                return int(f['start'])>=hit['end'] if strand==1 else int(f['end'])<=hit['start']
            same=[f for f in same if in_order(f)]
            if not same:return None,finding(role+' orientation','FAIL','No same-strand annotation lies in the required transcription order on this linear construct.')
        chosen=min(same,key=distance)
        return chosen,finding(role+' orientation','PASS',f'Annotated {chosen.get("label",role)} is on the cassette strand; distance {distance(chosen)} nt in transcription order. Function remains unverified.')
    promoter,pcheck=architecture(promoters,'Promoter'); term,tcheck=architecture(terminators,'Terminator')
    checks.extend([pcheck,tcheck])
    scope=(plan.settings if plan else cassette.annotations.get('expression_settings',{}))
    for role,item in [('Promoter',promoter),('Terminator',term)]:
        q=(item or {}).get('qualifiers',{})
        def one(key,q=q):  # bound explicitly: q is rebound by the loop
            value=q.get(key,''); return str(value[0] if isinstance(value,list) and value else value)
        compatible=(one('host')==scope.get('host') and one('polymerase')==(plan.results.get('polymerase') if plan else cassette.annotations.get('polymerase')))
        checks.append(finding(role+' host/polymerase scope','UNVERIFIED',
             'Imported host/polymerase annotations agree; independent functional evidence is still required.' if compatible else 'Host/polymerase identity and activity have not been established by sequence placement.'))
    # Check that an annotated terminator is not encountered between promoter and RNA.
    if promoter and strand in (-1,1):
        p_end=int(promoter['end'] if strand==1 else promoter['start'])%n
        rna_start=hit['start'] if strand==1 else hit['end']%n
        span=((rna_start-p_end)*strand)%n
        blocked=[t for t in terminators if t.get('strand')==strand and
                 ((int(t['start'] if strand==1 else t['end'])-p_end)*strand)%n<span]
        checks.append(finding('Transcription path','FAIL' if blocked else 'PASS','An annotated terminator precedes the RNA.' if blocked else 'No annotated terminator interrupts the promoter-to-cassette path.'))
    checks.append(finding('Primary transcript boundaries','UNVERIFIED','Cassette DNA is exact; vector-derived transcribed flanks, initiation/termination sites and mature RNA processing require boundary evidence.'))
    expected=cassette.annotations.get('intended_rna_transcript','').replace('U','T')
    genes=[f for f in features if f.get('feature_id')=='rna-cassette-rna_gene']
    # Compare the current construct, never the unchanged source cassette against itself.
    # An RNA region that could not be read is unknown, not changed. Reporting FAIL for
    # it would assert the RNA was altered when no comparison took place at all.
    actual=''; not_compared=''
    if expected and len(genes)!=1:
        not_compared=(f'{len(genes)} RNA gene features are annotated, so no single region could be '
                      'compared with the recorded intended RNA.')
    elif len(genes)==1:
        try: actual=extract_feature(result.sequence,genes[0])[0]
        except (ValueError,KeyError,TypeError) as exc:
            not_compared=(f'The annotated RNA region could not be read from the current construct ({exc}); '
                          'no comparison with the recorded intended RNA was possible.')
    if not_compared:
        checks.append(finding('RNA sequence preservation','UNVERIFIED',not_compared))
    else:
        checks.append(finding('RNA sequence preservation','PASS' if actual==expected and expected else 'FAIL' if expected else 'UNVERIFIED',
            'Current RNA region compared with recorded intended RNA; added context is separate.' if expected else 'No independent intended RNA sequence was supplied.'))
    checks.append(finding('Terminal stop codon','NOT APPLICABLE','Noncoding RNA is not translated; stop codons do not terminate transcription.'))
    if 'III' in (plan.results.get('polymerase','') if plan else cassette.annotations.get('polymerase','')):
        runs=[{'start_1b':m.start()+1,'sequence':m.group()} for m in re.finditer('T{4,}',actual)]
        checks.append(finding('Internal Pol III termination-like sequence','UNVERIFIED' if runs else 'PASS',
                              str(runs) if runs else 'No run of ≥4 T in the coding strand; this screen does not prove termination efficiency.'))
    checks.append(finding('Functional RNA expression','UNVERIFIED','Sequence checks do not establish processing, localization, RNA modification or RNP/ribosome assembly.'))
    return checks


def rna_review_details(result, feature=None):
    """One RNA review of the edited construct using preserved intent, current features and shared site logic."""
    from cloneone.core.contracts import MoleculeType, SequenceDocument
    from cloneone.legacy.restriction_tools import recognition_hits
    metadata=result.metadata or {}
    context=metadata.get('rna_review_context') or {}
    saved=context.get('cassette') or {}
    checks=[]; transcript=''; junctions=[]
    if feature:
        try:
            dna,_positions=extract_feature(result.sequence,feature)
            transcript=dna.replace('T','U')
            parts=feature_parts(feature,len(result.sequence))
            checks.append(finding('RNA location and orientation','PASS',
                f"{feature.get('label','RNA')}: "+'; '.join(f"{p['start']+1}–{p['end']} ({'+' if p['strand']==1 else '−'})" for p in parts)+'. Coordinates are 1-based; CDS frame is not applicable.'))
        except (ValueError,KeyError,TypeError) as exc:
            checks.append(finding('RNA location and orientation','UNVERIFIED',str(exc)))
    else:checks.append(finding('RNA location and orientation','UNVERIFIED','Select a mapped RNA feature; missing annotations are not inferred from a CDS.'))
    if saved:
        cassette=SequenceDocument(saved['name'],saved['sequence'],MoleculeType.DNA,
            features=deepcopy(saved.get('features') or []),annotations=deepcopy(saved.get('annotations') or {}))
        checks+=validate_rna_construct(result,cassette,location_feature=feature)
    elif transcript:
        cassette=SequenceDocument('Uploaded RNA region',transcript.replace('U','T'),MoleculeType.DNA)
        checks+=validate_rna_construct(result,cassette,location_feature=feature,intended_known=False)
    checks.append(finding('Construct integrity','PASS' if result.sequence and set(result.sequence)<=set('ACGT') else 'UNVERIFIED',
        f"{len(result.sequence):,} bp; SHA256 {sequence_sha256(result.sequence)}. Ambiguous bases cannot establish sequence identity."))
    problems=metadata.get('review_unmapped_features') or []
    changed=[f for f in result.features or [] if f.get('review_status')=='sequence_changed']
    checks.append(finding('Annotation mapping','UNVERIFIED' if problems or changed else 'PASS',
        f'{len(problems)} unmapped; {len(changed)} changed annotations require review.'))
    if context.get('compatibility'):
        checks.append(finding('RNA source / recipient compatibility','UNVERIFIED',context['compatibility']))
    circular=metadata.get('topology')=='circular'
    for label,boundary in [('5′ cloning junction',result.left_junction),('3′ cloning junction',result.right_junction)]:
        if boundary is None:
            junctions.append({'Junction':label,'Boundary (0-based)':'Unknown','Current DNA context':'Not supplied or no longer safely mapped'})
        else:
            n=len(result.sequence);b=boundary%n if circular else boundary
            left=''.join(result.sequence[i%n] for i in range(b-12,b)) if circular else result.sequence[max(0,b-12):b]
            right=''.join(result.sequence[i%n] for i in range(b,b+12)) if circular else result.sequence[b:min(n,b+12)]
            junctions.append({'Junction':label,'Boundary (0-based)':boundary,'Current DNA context':left+' | '+right})
    sites=[]
    for enzyme in context.get('enzymes') or []:
        hits=recognition_hits(result.sequence,enzyme,circular)
        sites.append({'Enzyme':enzyme,'Current recognition sites (1-based)':', '.join(str(h['start']+1) for h in hits) or 'None',
            'Cut boundaries':'; '.join(f"{c['top']}/{c['bottom']}" for h in hits for c in h['cuts'] if c['supported']) or 'None'})
    return dict(checks=checks,transcript=transcript,junctions=junctions,sites=sites,
                warnings=context.get('warnings') or [],primers=context.get('primers') or [])


def annotated_genbank(name, sequence, features, *, topology='circular', provenance=None):
    """Newly designed sequence export using exactly the displayed feature model.

    The LOCUS name is the construct's own name, not the program's. A reader
    takes the record's name as the sequence's name, so a file written under
    'CloneOne' comes back into the library, the workbench and every map title
    as 'CloneOne' rather than as the construct the person saved.
    """
    identifier=re.sub(r'[^A-Za-z0-9_.-]','_',name)[:40] or 'construct'
    record=SeqRecord(Seq(sequence),id=identifier,name=identifier[:16],description=name)
    summary={k:v for k,v in (provenance or {}).items() if k in
             {'method','enzyme','result_fingerprint','parent_fingerprint','payload_sha256','final_sha256'}}
    record.annotations={'molecule_type':'DNA','topology':topology,
                        'comment':f'CloneOne designed sequence; SHA256 {sequence_sha256(sequence)}; provenance {summary}; full provenance SHA256 {fingerprint(provenance or {})}'}
    for f in deepcopy(features or []):
        parts=feature_parts(f,len(sequence),require_strand=False)
        position_types={'BeforePosition':BeforePosition,'AfterPosition':AfterPosition}
        locations=[SimpleLocation(position_types.get(p.get('start_fuzzy'),int)(p['start']),
                                  position_types.get(p.get('end_fuzzy'),int)(p['end']),strand=p['strand']) for p in parts]
        location=CompoundLocation(locations) if len(locations)>1 else locations[0]
        q=deepcopy(f.get('qualifiers') or {});q.setdefault('label',[str(f.get('label') or f.get('type') or 'feature')])
        record.features.append(SeqFeature(location,type=str(f.get('type') or 'misc_feature'),qualifiers=q))
    output=io.StringIO();SeqIO.write(record,output,'genbank');return output.getvalue()


# -- how a final-review page presents a construct -------------------------
#
# No Streamlit and no Qt: the web panel and the Mac panel both call these.

FEATURE_TYPES_RNA = ("ncRNA", "rRNA", "tRNA", "misc_RNA", "tmRNA")
FEATURE_TYPES_CDS = ("CDS",)
FEATURE_TYPES_SHARED = (
    "misc_feature",
    "promoter",
    "terminator",
    "rep_origin",
    "primer_bind",
    "regulatory",
)
UNMAPPED_LOCATION = "Unmapped — review required"
CHANGED_ANNOTATION_WARNING = (
    "DNA changed within an annotation. Coordinates were recalculated, but its biological meaning "
    "and any source translation require review."
)
UNRESOLVED_WARNING = (
    "Some annotations cannot be safely mapped. Their source metadata is retained below; they are "
    "excluded from map coordinates."
)
EXPORT_NOTE = (
    "The preview is decoded from the downloadable TIFF. Only FASTA, GenBank and TIFF are exported "
    "here. Sequence review is not experimental validation."
)


def wrapped_sequence(sequence: str, width: int = 60) -> str:
    """The construct as the editor first shows it: 60 bases to a line."""

    sequence = str(sequence or "")
    return "\n".join(sequence[index : index + width] for index in range(0, len(sequence), width))


def review_feature_rows(features) -> list[dict[str, str]]:
    """One row per annotation, with its coordinates, status and review note."""

    import json

    rows = []
    for feature in features:
        parts = feature.get("parts") or [feature]
        if feature.get("review_status") == "unmapped":
            location = UNMAPPED_LOCATION
        else:
            location = "; ".join(f"{part['start'] + 1}–{part['end']}" for part in parts)
        rows.append(
            {
                "Name": feature.get("label", ""),
                "Type": feature.get("type", ""),
                "Coordinates (1-based)": location,
                "Strand": {1: "+", -1: "-"}.get(feature.get("strand"), "Unknown"),
                "Status": feature.get("review_status", "mapped"),
                "Qualifiers": json.dumps(feature.get("qualifiers") or {}, ensure_ascii=False),
                "Review note": feature.get("review_note", ""),
            }
        )
    return rows


def review_candidate_features(construct, *, rna: bool) -> list[dict]:
    """The annotations this review can validate: the RNA features, or the CDSs."""

    from cloneone.services.feature_coordinates import RNA_FEATURE_TYPES

    if rna:
        return [
            feature
            for feature in construct.features
            if str(feature.get("type", "")).lower() in RNA_FEATURE_TYPES
            or feature.get("feature_id") == "rna-cassette-rna_gene"
        ]
    return [
        feature
        for feature in construct.features
        if feature.get("cloneone_goi") or str(feature.get("type", "")).lower() == "cds"
    ]


def review_feature_types(*, rna: bool) -> tuple[str, ...]:
    """The feature types a missing annotation may be added as."""

    return (FEATURE_TYPES_RNA if rna else FEATURE_TYPES_CDS) + FEATURE_TYPES_SHARED


def goi_validation_rows(check: dict) -> list[dict[str, object]]:
    """The GOI/junction validation summary as one display row."""

    return [
        {
            "GOI": check["name"],
            "Coding start (1-based)": check["start_1b"],
            "Coding end (1-based)": check["end_1b"],
            "Strand": check["strand"],
            "GOI frame": check["frame"],
            "Selected frame matches": check["selected_frame_matches"],
            "CDS length divisible by 3": check["in_frame_length"],
            "Valid start": check["valid_start"],
            "Terminal stop": check["terminal_stop"],
            "Internal stop residues": ", ".join(map(str, check["internal_stops_1b"])) or "None",
            "CDS integrity": check["status"],
        }
    ]


# -- what this module can say about its own method --------------------------
PROVENANCE = MethodProvenance(
    evidence=(
        EvidenceRecord(
            kind=EvidenceKind.DIRECT_CALCULATION,
            statement=(
                "The assembled construct was checked against the parts it was "
                "built from: payload copy number, orientation and feature "
                "placement."
            ),
            method=(
                "Exact both-strand occurrence counting on the finished "
                "sequence, with circular topology where it applies"
            ),
            limitations=(
                "These are checks on sequence, and they pass or fail on "
                "sequence alone. A construct that passes is correctly "
                "assembled as described; whether it expresses, folds or "
                "functions is a separate question this does not address. A "
                "palindromic payload cannot have its orientation established "
                "and is reported as unverified rather than guessed."
            ),
        ),
    ),
)
