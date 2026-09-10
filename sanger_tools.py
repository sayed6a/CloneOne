from __future__ import annotations
from dataclasses import dataclass
from collections import Counter, defaultdict
import re
from Bio.Align import PairwiseAligner
from sequence_utils import reverse_complement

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
    return aligner.align(reference,query)[0]

def align_sanger_read(reference,name,sequence):
    candidates=[]
    for orientation,seq in [("Forward",sequence.upper()),("Reverse",reverse_complement(sequence.upper()))]:
        aln=_align_once(reference,seq)
        candidates.append((float(aln.score),orientation,seq,aln))
    _,orientation,oriented,aln=max(candidates,key=lambda x:x[0])

    coords=aln.coordinates
    ref_start=int(coords[0,0]);ref_end=int(coords[0,-1])
    query_start=int(coords[1,0]);query_end=int(coords[1,-1])
    r,q=_gapped_strings(reference,oriented,aln)

    matches=mismatches=gaps=0
    mismatch_positions=[]
    base_calls={}
    rp=ref_start
    for rb,qb in zip(r,q):
        if rb!="-":
            current_ref_pos=rp
            rp+=1
        else:
            current_ref_pos=max(ref_start,rp-1)

        if rb=="-" or qb=="-":
            gaps+=1
            continue

        # Keep actual aligned call at reference coordinate.
        base_calls[current_ref_pos]=qb

        if rb==qb:
            matches+=1
        else:
            mismatches+=1
            mismatch_positions.append(current_ref_pos+1)

    aligned_bases=matches+mismatches
    identity=100*matches/aligned_bases if aligned_bases else 0.0

    return SangerAlignment(
        name=name,sequence=sequence.upper(),oriented_sequence=oriented,
        orientation=orientation,score=float(aln.score),
        ref_start=ref_start,ref_end=ref_end,
        query_start=query_start,query_end=query_end,
        aligned_length=aligned_bases,matches=matches,mismatches=mismatches,
        gaps=gaps,identity=identity,ref_aligned=r,query_aligned=q,
        mismatch_positions=mismatch_positions,base_calls=base_calls
    )

def align_many(reference,reads):
    return [align_sanger_read(reference,name,seq) for name,seq in reads if seq]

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
    base=filename.rsplit("/",1)[-1]
    base=re.sub(r"\.(fasta|fa|fas|fna)$","",base,flags=re.I)
    # common Sanger naming: clone01_F, clone01_R, clone01_forward, clone01-reverse-1
    base=re.sub(r"([_-])(F|R|FORWARD|REVERSE|FW|REV)([_-]?\d+)?$","",base,flags=re.I)
    return base or filename

def consensus_from_alignments(reference,alignments,min_support=1,min_fraction=0.67):
    """
    Multi-read reference-coordinate consensus.
    Returns reference-length consensus plus disagreement table.
    Insertions relative to reference are intentionally not reconstructed here.
    """
    votes=defaultdict(Counter)
    read_names=defaultdict(list)

    for a in alignments:
        for pos,base in a.base_calls.items():
            if base in "ACGTN":
                votes[pos][base]+=1
                read_names[(pos,base)].append(a.name)

    consensus=list(reference)
    disagreements=[]
    for pos in sorted(votes):
        counts=votes[pos]
        total=sum(counts.values())
        top_base,top_n=counts.most_common(1)[0]
        frac=top_n/total if total else 0
        ref=reference[pos]
        if top_n>=min_support and frac>=min_fraction:
            consensus[pos]=top_base

        if len(counts)>1 or top_base!=ref:
            disagreements.append({
                "position":pos+1,
                "reference":ref,
                "consensus":top_base,
                "support":top_n,
                "depth":total,
                "fraction":frac,
                "counts":dict(counts),
                "supporting_reads":read_names[(pos,top_base)],
                "status":"CONFIRMED" if top_n>=min_support and frac>=min_fraction and top_base!=ref
                         else "CONFLICT" if len(counts)>1
                         else "LOW_SUPPORT"
            })

    return "".join(consensus),disagreements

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

        insert_cov=region_coverage_fraction(depth,insert_start,insert_end)
        left_cov=region_coverage_fraction(depth,left0,left1)
        right_cov=region_coverage_fraction(depth,right0,right1)

        confirmed=[x for x in conflicts if x["status"]=="CONFIRMED"]
        conflicts_only=[x for x in conflicts if x["status"]=="CONFLICT"]
        low_identity=[a for a in items if a.identity<min_identity]

        if insert_cov==1.0 and left_cov==1.0 and right_cov==1.0 and not confirmed and not conflicts_only and not low_identity:
            status="PASS"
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
            "Result":status,
            "_alignments":items,
            "_depth":depth,
            "_consensus":consensus,
            "_conflicts":conflicts,
        })
    return results
