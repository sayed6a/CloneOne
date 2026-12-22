from __future__ import annotations

import re
from collections import Counter, defaultdict
from dataclasses import dataclass, field

from Bio.Align import PairwiseAligner

from cloneone.legacy.sequence_utils import reverse_complement


@dataclass
class SangerAlignment:
    name:str
    sequence:str
    oriented_sequence:str
    orientation:str
    score:float
    ref_start:int
    ref_end:int
    query_start:int
    query_end:int
    aligned_length:int
    matches:int
    mismatches:int
    gaps:int
    identity:float
    ref_aligned:str
    query_aligned:str
    mismatch_positions:list
    base_calls:dict
    indels:list=field(default_factory=list)
    reference_coverage:float=0.0
    read_coverage:float=0.0
    status:str="aligned"
    quality_status:str="unavailable"
    base_qualities:dict=field(default_factory=dict)

def trim_sanger_sequence(sequence:str, trim_first:int=0, trim_last:int=0):
    seq=sequence.upper()
    trim_first=max(0,int(trim_first))
    trim_last=max(0,int(trim_last))
    if trim_first+trim_last >= len(seq):
        return ""
    return seq[trim_first:len(seq)-trim_last if trim_last else None]

def _gapped_strings(reference,query,alignment):
    coords=alignment.coordinates
    r_out=[];q_out=[]
    for k in range(coords.shape[1]-1):
        r0,r1=int(coords[0,k]),int(coords[0,k+1])
        q0,q1=int(coords[1,k]),int(coords[1,k+1])
        dr,dq=r1-r0,q1-q0
        if dr>0 and dq>0:
            m=min(dr,dq)
            r_out.append(reference[r0:r0+m]);q_out.append(query[q0:q0+m])
            if dr>m:r_out.append(reference[r0+m:r1]);q_out.append("-"*(dr-m))
            if dq>m:r_out.append("-"*(dq-m));q_out.append(query[q0+m:q1])
        elif dr>0:
            r_out.append(reference[r0:r1]);q_out.append("-"*dr)
        elif dq>0:
            r_out.append("-"*dq);q_out.append(query[q0:q1])
    return "".join(r_out),"".join(q_out)

def _align_once(reference,query):
    aligner=PairwiseAligner()
    aligner.mode="local"
    aligner.match_score=2
    aligner.mismatch_score=-2
    aligner.open_gap_score=-4
    aligner.extend_gap_score=-1
    if not reference or not query:
        return None
    alignments=aligner.align(reference,query)
    return next(iter(alignments), None)

def align_sanger_read(reference,name,sequence,qualities=None,min_base_quality=20):
    reference=reference.upper(); sequence=sequence.upper()
    if qualities is not None and len(qualities)!=len(sequence):
        raise ValueError("Sanger quality count must match the untrimmed supplied read length.")
    candidates=[]
    for orientation,seq in [("Forward",sequence),("Reverse",reverse_complement(sequence))]:
        aln=_align_once(reference,seq)
        if aln is not None:
            candidates.append((float(aln.score),orientation,seq,aln))
    if not candidates:
        return SangerAlignment(name,sequence,sequence,"Unresolved",0,0,0,0,0,0,0,0,0,0,"","",[],{},status="no_alignment")
    _,orientation,oriented,aln=max(candidates,key=lambda x:x[0])
    quality=list(qualities) if qualities is not None else None
    if quality is not None and orientation=="Reverse":
        quality.reverse()
    coords=aln.coordinates
    ref_start,ref_end=int(coords[0,0]),int(coords[0,-1])
    query_start,query_end=int(coords[1,0]),int(coords[1,-1])
    r,q=_gapped_strings(reference,oriented,aln)
    matches=mismatches=gaps=0
    mismatch_positions=[]; base_calls={}; base_qualities={}; indels=[]
    rp,qp=ref_start,query_start
    for rb,qb in zip(r,q):
        qual=quality[qp] if quality is not None and qp<len(quality) else None
        # Deletions have no called base: use the lower quality of their two flanks.
        if qb=="-" and quality is not None:
            flanks=quality[max(0,qp-1):min(len(quality),qp+1)]
            qual=min(flanks) if flanks else 0
        usable=qual is None or qual>=min_base_quality
        if rb=="-" or qb=="-":
            gaps+=1
            kind="insertion" if rb=="-" else "deletion"
            if usable:
                if indels and indels[-1]['type']==kind and ((kind=='insertion' and indels[-1]['start']==rp) or (kind=='deletion' and indels[-1]['end']==rp)):
                    event=indels[-1]; event['reference']+=rb.replace('-',''); event['alternate']+=qb.replace('-','')
                    if kind=='deletion': event['end']=rp+1
                else:
                    indels.append({'type':kind,'start':rp,'end':rp+(rb!='-'), 'reference':rb.replace('-',''),'alternate':qb.replace('-','')})
                if qb=='-': base_calls[rp]='-'
        else:
            if usable and qb in 'ACGT':
                base_calls[rp]=qb
                if qual is not None: base_qualities[rp]=qual
            if rb==qb and qb in 'ACGT': matches+=1
            else:
                mismatches+=1; mismatch_positions.append(rp+1)
        if rb!='-': rp+=1
        if qb!='-': qp+=1
    columns=matches+mismatches+gaps
    return SangerAlignment(name,sequence,oriented,orientation,float(aln.score),ref_start,ref_end,query_start,query_end,
        columns,matches,mismatches,gaps,100*matches/columns if columns else 0,r,q,mismatch_positions,base_calls,
        indels=indels,reference_coverage=(ref_end-ref_start)/len(reference),read_coverage=(query_end-query_start)/len(sequence),
        quality_status='filtered_phred' if quality is not None else 'unavailable',base_qualities=base_qualities)

def align_many(reference,reads):
    return [align_sanger_read(reference,read[0],read[1],qualities=read[2] if len(read)>2 else None) for read in reads if read[1]]

def combined_coverage(reference_length,alignments):
    depth=[0]*reference_length
    for a in alignments:
        for pos in a.base_calls:
            if 0<=pos<reference_length:
                depth[pos]+=1
    return depth

def covered_region(depth,start,end,min_depth=1):
    start=max(0,start);end=min(len(depth),end)
    if end<=start:return False
    return all(depth[i]>=min_depth for i in range(start,end))

def region_coverage_fraction(depth,start,end,min_depth=1):
    start=max(0,start);end=min(len(depth),end)
    if end<=start:return 0.0
    return sum(depth[i]>=min_depth for i in range(start,end))/(end-start)

def infer_clone_group(filename):
    if "__READ__" in filename: return filename.split("__READ__",1)[0]
    base=filename.rsplit("/",1)[-1]
    base=re.sub(r"\.(fasta|fa|fas|fna|fastq|fq|ab1|abi)$","",base,flags=re.I)
    # common Sanger naming: clone01_F, clone01_R, clone01_forward, clone01-reverse-1
    base=re.sub(r"([_-])(F|R|FORWARD|REVERSE|FW|REV)([_-]?\d+)?$","",base,flags=re.I)
    return base or filename

def consensus_from_alignments(reference,alignments,min_support=1,min_fraction=0.67):
    """Observed consensus with Ns for unobserved bases and supported indels retained.

    Variant coordinates remain reference coordinates even when the consensus length changes.
    """
    votes=defaultdict(Counter); read_names=defaultdict(list)
    for a in alignments:
        for pos,base in a.base_calls.items():
            if base in "ACGT-" and 0<=pos<len(reference):
                votes[pos][base]+=1; read_names[(pos,base)].append(a.name)
    consensus=['N']*len(reference); disagreements=[]
    for pos,counts in sorted(votes.items()):
        total=sum(counts.values()); top_base,top_n=counts.most_common(1)[0]
        frac=top_n/total; ref=reference[pos]
        supported=top_n>=min_support and frac>=min_fraction
        if supported: consensus[pos]='' if top_base=='-' else top_base
        if len(counts)>1 or top_base!=ref:
            disagreements.append({'type':'deletion' if top_base=='-' else 'substitution','position':pos+1,
                'reference':ref,'consensus':top_base,'support':top_n,'depth':total,'fraction':frac,'counts':dict(counts),
                'supporting_reads':read_names[(pos,top_base)],
                'status':'CONFIRMED' if supported and top_base!=ref else 'CONFLICT' if len(counts)>1 else 'LOW_SUPPORT'})
    insertions=defaultdict(Counter); names=defaultdict(list)
    for a in alignments:
        for event in a.indels:
            if event['type']=='insertion':
                insertions[event['start']][event['alternate']]+=1
                names[(event['start'],event['alternate'])].append(a.name)
    accepted={}
    for anchor,counts in sorted(insertions.items()):
        eligible=[a for a in alignments if a.ref_start<anchor<a.ref_end and anchor-1 in a.base_calls and anchor in a.base_calls]
        depth=max(len(eligible),sum(counts.values()))
        alt,n=counts.most_common(1)[0]; fraction=n/depth
        supported=n>=min_support and fraction>=min_fraction
        if supported: accepted[anchor]=alt
        disagreements.append({'type':'insertion','position':anchor+1,'anchor_0b':anchor,'reference':'-',
            'consensus':alt,'support':n,'depth':depth,'fraction':fraction,'counts':dict(counts),
            'supporting_reads':names[(anchor,alt)],'status':'CONFIRMED' if supported else 'CONFLICT'})
    observed=''.join(accepted.get(i,'')+base for i,base in enumerate(consensus))+accepted.get(len(reference),'')
    return observed,disagreements

def clone_level_results(reference,alignments,insert_start,insert_end,junction_flank=20,
                        min_identity=98.0,min_support=1,min_fraction=0.67):
    groups=defaultdict(list)
    for a in alignments:
        groups[infer_clone_group(a.name)].append(a)

    results=[]
    for clone,items in sorted(groups.items()):
        depth=combined_coverage(len(reference),items)
        consensus,conflicts=consensus_from_alignments(reference,items,min_support,min_fraction)

        left0=max(0,insert_start-junction_flank)
        left1=min(len(reference),insert_start+junction_flank)
        right0=max(0,insert_end-junction_flank)
        right1=min(len(reference),insert_end+junction_flank)

        insert_cov=region_coverage_fraction(depth,insert_start,insert_end,min_depth=min_support)
        left_cov=region_coverage_fraction(depth,left0,left1,min_depth=min_support)
        right_cov=region_coverage_fraction(depth,right0,right1,min_depth=min_support)

        confirmed=[x for x in conflicts if x["status"]=="CONFIRMED"]
        conflicts_only=[x for x in conflicts if x["status"]=="CONFLICT"]
        low_identity=[a for a in items if a.identity<min_identity]

        if insert_cov==1.0 and left_cov==1.0 and right_cov==1.0 and not conflicts and not low_identity and not any(a.indels for a in items):
            status="PASS"
        elif confirmed:
            status="FAIL"
        elif insert_cov==0 or (left_cov==0 and right_cov==0):
            status="FAIL"
        else:
            status="WARNING"

        results.append({
            "Clone":clone,
            "Reads":len(items),
            "Mean identity %":sum(a.identity for a in items)/len(items),
            "Insert coverage %":100*insert_cov,
            "5' junction coverage %":100*left_cov,
            "3' junction coverage %":100*right_cov,
            "Confirmed changes":len(confirmed),
            "Conflicts":len(conflicts_only),
            "Minimum read support":min_support,
            "Low-support differences":sum(x['status']=='LOW_SUPPORT' for x in conflicts),
            "Result":status,
            "Consensus scope":"Observed calls; N = unobserved/unsupported; supported indels retained",
            "Quality evidence":"Phred filtered" if all(a.quality_status=="filtered_phred" for a in items) else "Unavailable for some/all reads",
            "_alignments":items,
            "_depth":depth,
            "_consensus":consensus,
            "_conflicts":conflicts,
        })
    return results
