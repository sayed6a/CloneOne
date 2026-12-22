"""Strict feature extraction and immutable coordinate transforms."""
from copy import deepcopy

from Bio.Seq import Seq

# 'precursor_rna' is GenBank's own type for a pre-miRNA or pre-tRNA transcript:
# it names an RNA gene, like the mature types beside it.
RNA_FEATURE_TYPES = {'rrna', 'trna', 'ncrna', 'misc_rna', 'tmrna', 'snrna', 'snorna', 'mirna',
                     'lncrna', 'precursor_rna'}


def feature_parts(feature: dict, length: int, *, require_strand=True) -> list[dict]:
    strand = feature.get('strand')
    raw = feature.get('parts') or [feature]
    parts = []
    for p in raw:
        if p.get('ref') or p.get('ref_db'):
            raise ValueError('Remote feature parts require the referenced record; local coordinates cannot resolve them.')
        s, e = int(p['start']), int(p['end'])
        ps = p.get('strand', strand)
        if ps in ('1', '-1'):
            ps = int(ps)
        if not 0 <= s < e <= length:
            raise ValueError('Feature bounds must be nonempty, zero-based and within the record; use parts for a wrapped feature.')
        if ps not in (-1, 1) and require_strand:
            raise ValueError('The selected annotation has unresolved strand; specify its strand explicitly.')
        parts.append({'start': s, 'end': e, 'strand': ps, **{k:p[k] for k in ('start_fuzzy','end_fuzzy') if k in p}})
    if len({p['strand'] for p in parts}) > 1:
        raise ValueError('Mixed-strand feature parts require a curated transcript; they cannot be inferred as one RNA/CDS.')
    # Parser-provided compound parts retain biological extraction order, including origin joins.
    return parts


def extract_feature(sequence: str, feature: dict) -> tuple[str, list[int]]:
    pieces, source_map = [], []
    for p in feature_parts(feature, len(sequence)):
        s,e,strand=p['start'],p['end'],p['strand']
        pieces.append(str(Seq(sequence[s:e]).reverse_complement()) if strand==-1 else sequence[s:e])
        source_map.extend(range(e-1,s-1,-1) if strand==-1 else range(s,e))
    return ''.join(pieces), source_map


def map_insert_features(features, offset: int, insert_length: int, final_length: int, *, strand=1):
    """Transfer insert features to a circular final sequence, retaining split parts."""
    output=[]
    for f in deepcopy(features or []):
        parts=feature_parts(f,insert_length,require_strand=False)
        mapped=[]
        for p in parts:
            start,end=p['start'],p['end']
            fuzzy={k:p[k] for k in ('start_fuzzy','end_fuzzy') if p.get(k)}
            if strand==-1:
                start,end=insert_length-end,insert_length-start
                mirror={'BeforePosition':'AfterPosition','AfterPosition':'BeforePosition'}
                fuzzy={new:mirror.get(p[old],p[old]) for old,new in
                       (('end_fuzzy','start_fuzzy'),('start_fuzzy','end_fuzzy')) if p.get(old)}
            a,b=offset+start,offset+end
            while a>=final_length:
                a-=final_length; b-=final_length
            ps=p['strand']*strand if p['strand'] in (-1,1) else None
            if b>final_length:
                chunks=[{'start':a,'end':final_length,'strand':ps},{'start':0,'end':b-final_length,'strand':ps}]
                if fuzzy.get('start_fuzzy'): chunks[0]['start_fuzzy']=fuzzy['start_fuzzy']
                if fuzzy.get('end_fuzzy'): chunks[1]['end_fuzzy']=fuzzy['end_fuzzy']
                if ps==-1:
                    chunks.reverse()
                mapped.extend(chunks)
            else:
                mapped.append({'start':a,'end':b,'strand':ps,**fuzzy})
        # Parts are already in biological extraction order. Mirroring positions
        # and strands preserves that order; reversing the list would reorder exons.
        f.update(start=min(p['start'] for p in mapped),end=max(p['end'] for p in mapped),
                 strand=mapped[0]['strand'],parts=mapped)
        remap_location_qualifiers(f,lambda i:(offset+(i if strand==1 else insert_length-1-i))%final_length)
        output.append(f)
    return output


def sequence_occurrences(sequence: str, query: str, *, circular=False) -> list[dict]:
    if not query or len(query)>len(sequence):
        return []
    seq=sequence.upper(); q=query.upper()
    search=seq+seq[:len(q)-1] if circular else seq
    results=[]; rc=str(Seq(q).reverse_complement())
    for strand,needle in [(1,q)]+([] if rc==q else [(-1,rc)]):
        start=search.find(needle)
        while start>=0 and start<len(seq):
            results.append({'start':start,'end':start+len(q),'strand':None if rc==q else strand,
                            'orientation_informative':rc!=q,'wraps_origin':start+len(q)>len(seq)})
            start=search.find(needle,start+1)
    return sorted(results,key=lambda x:x['start'])


def remap_location_qualifiers(feature, position_map):
    """Remap supported local transl_except coordinates; quarantine unsupported forms."""
    import re
    qualifiers=feature.get('qualifiers') or {}
    exceptions=qualifiers.get('transl_except',[])
    if isinstance(exceptions,str):exceptions=[exceptions]
    if not exceptions:return
    mapped=[]
    for text in exceptions:
        match=re.fullmatch(r'\(pos:(complement\()?([0-9]+)(?:\.\.([0-9]+))?\)?,aa:([A-Za-z*]+)\)',str(text).replace(' ',''))
        if not match:break
        lo,hi=int(match[2])-1,int(match[3] or match[2])
        # An exception must refer to one codon; reject unbounded source ranges.
        if lo<0 or hi-lo!=3:break
        coords=[position_map(i) for i in range(lo,hi)]
        if not coords or any(i is None for i in coords):break
        if sorted(coords)!=list(range(min(coords),max(coords)+1)):break
        reverse=(coords[-1]<coords[0]) != bool(match[1])
        location=f'{min(coords)+1}..{max(coords)+1}'
        if reverse:location=f'complement({location})'
        mapped.append(f'(pos:{location},aa:{match[4]})')
    qualifiers.setdefault('source_transl_except',list(exceptions))
    if len(mapped)==len(exceptions):qualifiers['transl_except']=mapped
    else:
        qualifiers.pop('transl_except',None)
        feature['review_qualifier_warning']='Translation exception coordinates require review; source values retained.'
