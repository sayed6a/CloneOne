"""Explicit GFF3/GTF/genePred import; .gp remains GenPept in sequence input."""
import hashlib
import re
from urllib.parse import unquote

from cloneone.services.analysis_identity import sequence_sha256


def import_transcript_annotations(text, *, format, sequence_id, sequence_length):
    if format not in {'GFF3','GTF','genePred'}: raise ValueError('Explicit annotation format required.')
    if len(text.encode())>10_000_000: raise ValueError('Annotation import exceeds 10 MB; subset to the input contig.')
    groups={}
    for line_no,line in enumerate(text.splitlines(),1):
        if not line.strip() or line.startswith('#'): continue
        row=line.rstrip().split('\t')
        try:
            if format=='genePred':
                if len(row)<10: raise ValueError('genePred requires at least 10 columns (without a bin column).')
                name,chrom,strand=row[:3]
                if chrom!=sequence_id: continue
                count=int(row[7]);starts=[int(x) for x in row[8].rstrip(',').split(',')];ends=[int(x) for x in row[9].rstrip(',').split(',')]
                if len(starts)!=count or len(ends)!=count: raise ValueError('genePred exon count differs from coordinates.')
                exons=[{'start':a,'end':b,'strand':1 if strand=='+' else -1} for a,b in zip(starts,ends)]
                cdsstart,cdsend=int(row[5]),int(row[6]);cds=[]
                for part in exons:
                    a,b=max(part['start'],cdsstart),min(part['end'],cdsend)
                    if a<b: cds.append(dict(part,start=a,end=b,phase=None))
                groups[name]={'strand':strand,'exon':exons,'CDS':cds,'source':format}
                continue
            if len(row)!=9: raise ValueError('GFF3/GTF requires 9 tab-separated columns.')
            chrom,source,kind,a,b,_score,strand,phase,attributes=row
            if chrom!=sequence_id or kind not in {'exon','CDS'}: continue
            attrs=dict(re.findall(r'(\S+)\s+"([^"]*)"',attributes)) if format=='GTF' else {unquote(k):unquote(v) for field in attributes.split(';') if '=' in field for k,v in [field.split('=',1)]}
            parents=attrs.get('transcript_id') or attrs.get('Parent')
            if not parents: raise ValueError('Exon/CDS row needs transcript_id or Parent.')
            for name in parents.split(','):
                group=groups.setdefault(name,{'strand':strand,'exon':[],'CDS':[],'source':source})
                if group['strand']!=strand: raise ValueError('Transcript has mixed strands.')
                group[kind].append({'start':int(a)-1,'end':int(b),'strand':1 if strand=='+' else -1,
                                    'phase':None if phase=='.' else int(phase)})
        except (ValueError,IndexError) as exc: raise ValueError(f'Annotation line {line_no}: {exc}') from exc
    features=[]
    for name,group in groups.items():
        if group['strand'] not in ('+','-'): raise ValueError(f'Unresolved strand for transcript {name}.')
        strand=1 if group['strand']=='+' else -1
        for kind in ('exon','CDS'):
            parts=sorted(group[kind],key=lambda p:p['start'],reverse=strand==-1)
            if not parts: continue
            if any(not 0<=p['start']<p['end']<=sequence_length for p in parts): raise ValueError('Annotation bounds exceed the selected input record.')
            genomic=sorted(parts,key=lambda p:p['start'])
            if any(p['end']>q['start'] for p,q in zip(genomic,genomic[1:])): raise ValueError('Overlapping transcript parts require a curated model.')
            qualifiers={'transcript_id':[name],'source':[group['source']],'annotation_format':[format]}
            if kind=='CDS':
                first_phase=parts[0].get('phase') or 0
                if first_phase not in (0,1,2): raise ValueError('CDS phase must be 0, 1 or 2.')
                cumulative=0
                for i,part in enumerate(parts):
                    expected=first_phase if i==0 else (3-(cumulative-first_phase)%3)%3
                    if part.get('phase') is not None and part['phase']!=expected: raise ValueError(f'Inconsistent CDS phase in {name}.')
                    cumulative+=part['end']-part['start']
                qualifiers['codon_start']=[str(first_phase+1)]
                features.append({'type':'CDS','label':name,'feature_id':name+':CDS','start':min(p['start'] for p in parts),
                    'end':max(p['end'] for p in parts),'strand':strand,'parts':parts,'qualifiers':qualifiers,
                    'phase_status':'imported' if any(p.get('phase') is not None for p in parts) else 'unavailable; first phase assumed 0'})
            else:
                for i,part in enumerate(parts):
                    features.append({'type':'exon','label':name+f' exon {i+1}',**part,'qualifiers':dict(qualifiers),'feature_id':name+f':exon:{i+1}'})
    if not features: raise ValueError('No matching transcript features; check the contig identifier and explicit format.')
    return {'features':features,'format':format,'sequence_id':sequence_id,'annotation_sha256':hashlib.sha256(text.encode('utf-8')).hexdigest(),
            'evidence':'Imported coordinate annotation; no ab initio splice prediction performed.'}
