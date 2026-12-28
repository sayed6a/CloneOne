"""INSDC CDS qualifiers with explicit conflicts and source-coordinate exceptions."""
import re

from Bio.Data import CodonTable
from Bio.Seq import Seq

from cloneone.services.feature_coordinates import extract_feature


def qualifier_values(feature, name):
    value=(feature.get('qualifiers') or {}).get(name,[])
    return list(value) if isinstance(value,(list,tuple)) else [value]


def annotated_cds(sequence, feature):
    raw,source_map=extract_feature(sequence.replace('U','T'),feature)
    offset=int((qualifier_values(feature,'codon_start') or [1])[0])-1
    if offset not in (0,1,2): raise ValueError('CDS codon_start must be 1, 2 or 3.')
    code=int((qualifier_values(feature,'transl_table') or [1])[0])
    if code not in CodonTable.unambiguous_dna_by_id: raise ValueError('Unknown annotated translation table.')
    return {'sequence':raw[offset:],'source_coordinates_0b':source_map[offset:],
            'raw_feature_sequence':raw,'codon_start':offset+1,'translation_table':code,
            'translation_exceptions':qualifier_values(feature,'transl_except'),
            'imported_translation':str((qualifier_values(feature,'translation') or [''])[0]).replace(' ',''),
            'partial':bool(feature.get('partial') or offset or any(p.get(k) for p in (feature.get('parts') or [feature]) for k in ('start_fuzzy','end_fuzzy'))),
            'pseudo':any(k in (feature.get('qualifiers') or {}) for k in ('pseudo','pseudogene')),
            'protein_id':str((qualifier_values(feature,'protein_id') or [''])[0]),
            'transcript_id':str((qualifier_values(feature,'transcript_id') or [''])[0])}


def translate_annotated_cds(candidate, *, genetic_code=None, override_annotation=False):
    annotation_code=candidate.get('translation_table')
    if annotation_code and genetic_code is not None and int(genetic_code)!=int(annotation_code) and not override_annotation:
        raise ValueError(f'Imported CDS uses table {annotation_code}; explicitly select annotation or confirm a genetic-code override.')
    code=int(genetic_code if genetic_code is not None else annotation_code or 1)
    table=CodonTable.unambiguous_dna_by_id[code]
    sequence=candidate['sequence'].upper().replace('U','T'); usable=sequence[:len(sequence)//3*3]
    if not usable: raise ValueError('Selected CDS has no complete codons.')
    protein=list(str(Seq(usable).translate(table=code)))
    if not candidate.get('partial') and usable[:3] in table.start_codons:
        protein[0]='M'
    source_map=candidate.get('source_coordinates_0b',[])
    for exception in candidate.get('translation_exceptions',[]):
        match=re.fullmatch(r'\(pos:(?:complement\()?([0-9]+)(?:\.\.([0-9]+))?\)?,aa:([A-Za-z*]+)\)',str(exception).replace(' ',''))
        if not match: raise ValueError(f'Unsupported transl_except syntax: {exception}; supply a curated translation.')
        lo,hi=int(match[1])-1,int(match[2] or match[1]); aa={'Sec':'U','Pyl':'O','TERM':'*'}.get(match[3])
        if aa is None: raise ValueError(f'Unsupported transl_except amino acid: {match[3]}')
        indices=[i for i,p in enumerate(source_map[:len(usable)]) if lo<=p<hi]
        if len(indices)!=3 or indices!=list(range(indices[0],indices[0]+3)) or indices[0]%3:
            raise ValueError('transl_except does not map to one complete selected CDS codon.')
        protein[indices[0]//3]=aa
    protein=''.join(protein); imported=candidate.get('imported_translation','')
    validation='UNVERIFIED: no imported translation'
    if imported:
        validation='PASS' if protein.removesuffix('*')==imported.removesuffix('*') else 'FAIL: calculated translation differs from imported translation'
    return protein, {'genetic_code':code,'annotation_code':annotation_code,'annotation_override':bool(override_annotation),
                     'translation_check':validation,'partial':bool(candidate.get('partial')),
                     'pseudo':bool(candidate.get('pseudo')),'trailing_incomplete_bases':len(sequence)%3,
                     'exceptions_applied':candidate.get('translation_exceptions',[]),'coding_dna':usable}
