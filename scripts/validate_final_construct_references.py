"""Check final-review metadata transfer using the frozen, external reference ZIP.

Usage: python scripts/validate_final_construct_references.py reference.zip output.json
No references are downloaded or bundled with the application.
"""
import hashlib
import json
import platform
import sys
import time
import zipfile
from copy import deepcopy
from io import BytesIO, StringIO
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import Bio
from Bio import SeqIO

from cloneone.legacy.cloning_tools import gibson_design
from cloneone.legacy.final_review_tools import (
    apply_review_edit,
    final_sequence_exports,
    goi_validation,
    payload_document_from_record,
    prepare_review_construct,
)
from cloneone.legacy.sequence_utils import parse_sequence_upload
from cloneone.services.construct_validation import finalize_construct
from cloneone.services.feature_coordinates import extract_feature


def validate(archive):
    started=time.perf_counter()
    results=[]
    with zipfile.ZipFile(archive) as z:
        root='CloneOne_Reference_Test_Data/'
        manifest=json.loads(z.read(root+'reference_panel.json'))
        by_id={r['accession']:r for r in manifest['records']}
        panel=[('AH002844.2','INS'),('NM_002046.7','GAPDH'),
               ('NM_001101.5','ACTB'),('NC_012920.1','COX1')]
        for accession,gene in panel:
            entry=by_id[accession];data=z.read(root+'references/'+entry['filename'])
            assert hashlib.sha256(data).hexdigest()==entry['file_sha256']
            oracle=SeqIO.read(StringIO(data.decode()),'genbank')
            source_cds=next(f for f in oracle.features if f.type=='CDS' and gene in f.qualifiers.get('gene',[]))
            expected_dna=str(source_cds.extract(oracle.seq))
            expected_protein=source_cds.qualifiers['translation'][0]
            upload=BytesIO(data);upload.name=entry['filename']
            record=parse_sequence_upload(upload)[0]
            selected=next(f for f in record['features'] if f['type']=='CDS' and gene in f['qualifiers'].get('gene',[]))
            record.update(selected_feature=selected,selected_sequence=expected_dna)
            payload=payload_document_from_record(record,gene)
            assert not payload.annotations['cloning_metadata_warnings']
            result=gibson_design('GCGCATCGATCGTACGTACG',payload.sequence,8,overlap=5,circular=False)[0]
            cr=prepare_review_construct(finalize_construct(result,payload,circular=False))
            f=next(f for f in cr.features if f.get('cloneone_goi'))
            check=goi_validation(cr,f)
            assert extract_feature(cr.sequence,f)[0]==expected_dna
            assert check['protein'].removesuffix('*')==expected_protein
            assert f['start']==8 and f['end']==8+len(expected_dna)
            edited=apply_review_edit(cr,1,1,'T')
            updated=next(f for f in edited.features if f.get('cloneone_goi'))
            assert updated['start']==9 and updated['end']==9+len(expected_dna)
            output=final_sequence_exports(edited,gene+'_reviewed','linear',translation_sequence=edited.sequence)
            gb=SeqIO.read(StringIO(output['genbank']),'genbank')
            fa=SeqIO.read(StringIO(output['fasta']),'fasta')
            assert str(gb.seq)==str(fa.seq)==edited.sequence
            final_cds=next(f for f in gb.features if f.type=='CDS' and gene in f.qualifiers.get('gene',[]))
            assert str(final_cds.extract(gb.seq))==expected_dna
            for key,value in source_cds.qualifiers.items():
                assert final_cds.qualifiers[key]==value, (accession,key)
            results.append(dict(accession=accession,gene=gene,source_url=entry['source_url'],
                input_sha256=entry['file_sha256'],source_parts=len(source_cds.location.parts),
                source_strand=source_cds.location.strand,translation_table=check['translation_table'],
                payload_length=len(expected_dna),protein_length=len(expected_protein),
                final_sequence_sha256=hashlib.sha256(edited.sequence.encode()).hexdigest(),
                result='PASS'))
    return dict(scope='Coordinate, sequence and qualifier transfer; not an independent biological benchmark',
                snapshot_date=manifest['retrieved_utc'],python=platform.python_version(),biopython=Bio.__version__,
                elapsed_seconds=round(time.perf_counter()-started,3),results=results)


if __name__=='__main__':
    report=validate(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(f"{len(report['results'])} frozen-reference transfers passed in {report['elapsed_seconds']} s")
