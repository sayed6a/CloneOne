"""Run offline against accession- and byte-pinned GenBank records.

Reference files are development data, shipped separately from the application.
No external program, database download or network request occurs in this runner.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import random
import sys
from collections import Counter
from copy import deepcopy
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import Bio
from Bio import SeqIO
from Bio.Seq import Seq

from cloneone import __version__
from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.legacy.sequence_utils import _record_features
from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds
from cloneone.services.feature_coordinates import extract_feature, map_insert_features
from cloneone.services.rna_analysis import (
    EUKARYOTIC_DOMAIN,
    PROKARYOTIC_DOMAIN,
    classify_rna_sequence,
)
from cloneone.services.sequence_io import document_from_legacy_record

RNA_TYPES={'rRNA','tRNA','ncRNA','tmRNA'}


def evaluate_record(spec, root, *, rna_cloning=False):
    path=Path(root)/spec['filename']
    result={'accession':spec['accession'],'filename':spec['filename'],'status':'NOT_RUN',
            'source_url':spec['source_url'],'checks':[],'rna_cases':[]}
    if not path.is_file():
        result['reason']='Pinned reference file unavailable'
        return result
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=spec['file_sha256']:
        result.update(status='FAIL',reason='Reference bytes differ from the pinned snapshot')
        return result
    record=SeqIO.read(io.StringIO(raw.decode('utf-8')),'genbank')
    if record.id!=spec['accession']:
        result.update(status='FAIL',reason='Accession/version differs from manifest')
        return result
    sequence=str(record.seq).upper()
    features=_record_features(record)
    def check(name,ok,details=''):
        result['checks'].append({'check':name,'status':'PASS' if ok else 'FAIL','details':details})
    domain=EUKARYOTIC_DOMAIN if 'Eukaryota' in record.annotations.get('taxonomy',[]) else PROKARYOTIC_DOMAIN
    if spec['scope']=='cds':
        document=document_from_legacy_record({'name':record.id,'sequence':sequence,
            'annotations':record.annotations,'features':features},original_content=raw)
        check('Imported molecule/alphabet usable',document.is_valid)
        cds=[f for f in features if f['type']=='CDS']
        check('Annotated CDS available',bool(cds))
        for feature in cds:
            try:
                candidate=annotated_cds(sequence,feature)
                protein,validation=translate_annotated_cds(candidate)
                expected=''.join((feature.get('qualifiers',{}).get('translation') or []))
                check('CDS equals imported reference translation',bool(expected) and protein.removesuffix('*')==expected,
                      f'{feature.get("label", "CDS")}; {len(protein.removesuffix("*"))} aa; code {validation["genetic_code"]}')
            except ValueError as exc: check('Annotated CDS translation',False,str(exc))
        # Coding mRNA is a negative control for structural-RNA overclassification.
        raw_call=classify_rna_sequence(SequenceDocument('blind',sequence,MoleculeType.DNA),domain=domain).results['classification']
        check('Coding mRNA not assigned a structural RNA',not raw_call['structural_rna_likely'])
    else:
        original=[f for f in record.features if f.type in RNA_TYPES and f.location is not None]
        parsed=[f for f in features if f['type'] in RNA_TYPES]
        check('RNA feature inventory retained',len(original)==len(parsed) and bool(parsed))
        cloning_cases=set()
        for index,(source,feature) in enumerate(zip(original,parsed)):
            label=feature.get('label') or f'RNA_{index+1}'
            extracted,_=extract_feature(sequence,feature)
            check('Feature equals INSDC extraction',extracted==str(source.extract(record.seq)),label)
            mirror=map_insert_features([feature],0,len(sequence),len(sequence),strand=-1)[0]
            # Only build the genome reverse complement once per record.
            if index==0: reverse=str(Seq(sequence).reverse_complement())
            check('Reverse-complement feature invariant',extract_feature(reverse,mirror)[0]==extracted,label)
            scoped={'type':feature['type'],'start':0,'end':len(extracted),'strand':1,
                    'label':label,'qualifiers':deepcopy(feature.get('qualifiers',{}))}
            annotated=classify_rna_sequence(SequenceDocument('anonymous',extracted,MoleculeType.DNA,features=[scoped]),domain=domain).results['classification']
            blind=classify_rna_sequence(SequenceDocument('anonymous',extracted,MoleculeType.DNA),domain=domain).results['classification']
            case={'feature':label,'type':feature['type'],'length_nt':len(extracted),
                  'annotation_call':annotated,'blind_call':blind,
                  'truth_scope':'Imported reference feature; annotation consistency is not independent prediction accuracy.'}
            if spec.get('expected_subtype'):
                check('Small nuclear RNA subtype retained',annotated['subtype']==spec['expected_subtype'],label)
            result['rna_cases'].append(case)
            if rna_cloning and (feature['type'],feature.get('strand')) not in cloning_cases:
                cloning_cases.add((feature['type'],feature.get('strand')))
                evaluate_rna_cloning(record,raw,features,feature,str(source.extract(record.seq)),check)

    result['status']='PASS' if all(c['status']=='PASS' for c in result['checks']) else 'FAIL'
    result['length_nt']=len(record)
    result['file_sha256']=spec['file_sha256']
    return result



def evaluate_rna_cloning(record,raw,features,feature,expected,check):
    """One representative per RNA type/strand: INSDC extraction → cassette → ligation → edited export."""
    from cloneone.legacy.cloning_tools import gibson_design
    from cloneone.legacy.final_review_tools import (
        apply_review_edit,
        final_sequence_exports,
        prepare_review_construct,
    )
    from cloneone.services.construct_validation import finalize_construct
    from cloneone.services.rna_expression import (
        RNA_INPUT_ORIENTATIONS,
        annotate_rna_cassette,
        assemble_rna_expression_cassette,
        resolve_rna_expression_sequence,
        rna_cassette_provenance,
    )
    label=feature.get('label') or record.id
    document=document_from_legacy_record(dict(name=label,sequence=str(record.seq),features=features,annotations=record.annotations),original_content=raw)
    check('RNA cloning import alphabet usable',document.is_valid,label)
    resolved=resolve_rna_expression_sequence(document.sequence,molecule_type=document.molecule_type,
        orientation=RNA_INPUT_ORIENTATIONS[3],features=features,feature_index=features.index(feature),selection_mode='feature')
    check('RNA cloning extraction matches INSDC',resolved['dna_insert']==expected.replace('U','T'),label)
    cassette=assemble_rna_expression_cassette(name=document.name,rna_sequence=resolved['dna_insert'],component_sequences={},required_components=[])
    cassette=annotate_rna_cassette(cassette,document,resolved)
    cassette.annotations['intended_rna_transcript']=resolved['rna_transcript']
    # Fixed synthetic vector and explicit insertion position: not a claimed expression vector.
    vector='GACTGCATAGCTACGATGACTAGCTGACATGCATCGACTGATCGTAGCTAGCAT'
    result,_,_=gibson_design(vector,cassette.sequence,20,15,[])
    result=finalize_construct(result,cassette)
    result.metadata.update(review_kind='rna',goi_source_metadata=rna_cassette_provenance(cassette))
    gene=next(f for f in result.features if f.get('feature_id')=='rna-cassette-rna_gene')
    check('RNA gene mapped to actual ligation interval',gene['start']==20 and gene['end']==20+len(expected) and gene['strand']==1,label)
    check('RNA feature qualifiers retained',all(gene.get('qualifiers',{}).get(k)==v for k,v in feature.get('qualifiers',{}).items()),label)
    edited=apply_review_edit(prepare_review_construct(result),0,0,'A')
    output=final_sequence_exports(edited,label+'_reviewed','circular',translation_sequence=edited.sequence,acknowledge_review=True)
    fasta=SeqIO.read(io.StringIO(output['fasta']),'fasta');genbank=SeqIO.read(io.StringIO(output['genbank']),'genbank')
    check('RNA FASTA/GenBank contain edited construct',str(fasta.seq)==str(genbank.seq)=='A'+vector[:20]+expected.replace('U','T')+vector[20:],label)
    matching=[f for f in genbank.features if f.type==feature['type'] and int(f.location.start)==21]
    check('Edited GenBank extracts the intended RNA',any(str(f.extract(genbank.seq))==expected.replace('U','T') for f in matching),label)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data',type=Path,required=True)
    parser.add_argument('--manifest',type=Path,default=Path(__file__).with_name('reference_panel.json'))
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--rna-cloning',action='store_true',help='Also validate representative RNA cloning, annotation and edited-export contracts.')
    args=parser.parse_args()
    manifest=json.loads(args.manifest.read_text(encoding="utf-8"))
    results=[]
    for spec in manifest['records']:
        try: results.append(evaluate_record(spec,args.data,rna_cloning=args.rna_cloning))
        except (OSError,ValueError,KeyError) as exc:
            results.append({'accession':spec['accession'],'status':'FAIL','reason':str(exc),'checks':[],'rna_cases':[]})
    cases=[case for row in results for case in row['rna_cases']]
    counts=Counter(row['status'] for row in results)
    blind_supported=sum(case['blind_call']['structural_rna_likely'] for case in cases)
    report={'generated_at':datetime.now(timezone.utc).isoformat(),'cloneone_version':__version__,
            'python':sys.version.split()[0],'biopython':Bio.__version__,'rna_cloning_contracts':args.rna_cloning,
            'manifest_sha256':hashlib.sha256(args.manifest.read_bytes()).hexdigest(),
            'record_status_counts':dict(counts),'sequence_feature_checks':sum(len(r['checks']) for r in results),
            'rna_feature_count':len(cases),'blind_supported_call_count':blind_supported,
            'blind_unresolved_rate':(len(cases)-blind_supported)/len(cases) if cases else None,
            'model_prediction_precision_recall':'NOT_RUN: no trained RNA family/topology/solubility model invoked',
            'scientific_scope':'Parser, annotation translation and coordinate invariants on public records. These checks do not establish expression or biological predictive accuracy.',
            'records':results}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='records'},indent=2))
    return 1 if counts.get('FAIL') else 2 if counts.get('NOT_RUN') else 0


if __name__=='__main__':
    raise SystemExit(main())
