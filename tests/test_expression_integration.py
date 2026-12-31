"""Sequence invariants for the reviewed changes and newly linked expression tools."""
import io
import json
import random
import subprocess
from copy import deepcopy

import pytest
from Bio import SeqIO
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.legacy.cloning_tools import ConstructResult, gibson_design, golden_gate_design
from cloneone.legacy.restriction_tools import cut_positions, recognition_hits
from cloneone.legacy.sanger_tools import align_sanger_read, clone_level_results
from cloneone.services.analysis_identity import fingerprint
from cloneone.services.cds_annotations import annotated_cds, translate_annotated_cds
from cloneone.services.construct_validation import (
    annotated_genbank,
    finalize_construct,
    validate_rna_construct,
)
from cloneone.services.eukaryotic_analysis import (
    TRANSCRIPT_ALIGNMENT_INPUT_TYPE,
    align_transcript_to_genome,
    document_with_annotation_text,
    inspect_eukaryotic_sequence,
)
from cloneone.services.expression_host_analysis import analyze_expression_hosts
from cloneone.services.feature_coordinates import (
    extract_feature,
    map_insert_features,
    sequence_occurrences,
)
from cloneone.services.primer_thermodynamics import full_oligo_structures
from cloneone.services.protein_dna_design import (
    analyze_coding_dna,
    design_dna_from_protein,
    load_codon_frequencies,
)
from cloneone.services.rna_expression import (
    RNA_INPUT_ORIENTATIONS,
    assemble_rna_expression_cassette,
    resolve_rna_expression_sequence,
)
from cloneone.services.rna_folding import fold_rna
from cloneone.services.scientific_evidence import (
    evidence_template,
    infernal_tblout,
    load_evidence,
    trnascan_table,
)
from cloneone.services.transcript_annotations import import_transcript_annotations


def dna(n,seed=861):
    rng=random.Random(seed);return ''.join(rng.choices('ACGT',k=n))


@pytest.mark.parametrize('enzyme',['BsaI','BsmBI','AarI'])
def test_type_iis_physical_fragments_reassemble(enzyme):
    vector,insert=dna(180),dna(51,3)
    result=golden_gate_design(vector,insert,0,'AATG','GCTT',enzyme=enzyme)
    assert result.success,result.message
    assert result.sequence=='AATG'+insert+'GCTT'+vector
    assert not recognition_hits(result.sequence,enzyme,True)
    for key in ('payload_preparation','vector_preparation'):
        part=result.metadata[key]
        cuts=cut_positions(part['pcr_product'],enzyme)
        assert part['pcr_product'][min(cuts):max(cuts)]==part['top_strand_fragment']
        assert part['pcr_product'].startswith(part['forward_primer'])
        assert part['pcr_product'].endswith(str(Seq(part['reverse_primer']).reverse_complement()))


@pytest.mark.parametrize('enzyme',['BsaI','BsmBI','AarI'])
def test_type_iis_reverse_cut_geometry(enzyme):
    from cloneone.legacy.enzyme_data import ENZYMES
    motif=ENZYMES[enzyme]['site'];seq='A'*30+str(Seq(motif).reverse_complement())+'C'*30
    hit=recognition_hits(seq,enzyme)[0]
    assert hit['start']==30 and hit['strand']==-1
    assert hit['cuts'][0]['top'] in cut_positions(seq,enzyme)
    naked=recognition_hits(motif,enzyme)
    assert naked and not naked[0]['cuts'][0]['supported']


def test_cassette_features_survive_assembly_and_genbank_without_mutation():
    cassette=assemble_rna_expression_cassette(name='RNA',rna_sequence=dna(35),component_sequences={'five_prime_context':'AACCTT','three_prime_context':'GGTTCC'},required_components=[])
    before=deepcopy(cassette.features)
    result,_,_=gibson_design(dna(200,18),cassette.sequence,0,25)
    final=finalize_construct(result,cassette)
    mapped=[f for f in final.features if f.get('cloneone_payload_feature')]
    assert len(mapped)==3 and cassette.features==before
    record=SeqIO.read(io.StringIO(annotated_genbank('test',final.sequence,final.features)),'genbank')
    rna=next(f for f in record.features if f.type=='ncRNA')
    assert str(rna.extract(record.seq))==dna(35)


def test_circular_feature_mapping_and_palindrome():
    features=[{'type':'ncRNA','start':0,'end':8,'strand':1,'label':'wrapped'}]
    mapped=map_insert_features(features,18,8,24)
    assert [(p['start'],p['end']) for p in mapped[0]['parts']]==[(18,24),(0,2)]
    seq='GGTTAACC'*3; q=seq[21:]+seq[:3]
    assert any(h['wraps_origin'] for h in sequence_occurrences(seq,q,circular=True))
    assert sequence_occurrences('AAAGAATTCTTT','GAATTC')[0]['strand'] is None


def test_compound_rna_and_partial_boundary_retained():
    seq='AAAACCCCGGGGTTTT'
    feature={'type':'ncRNA','start':0,'end':16,'strand':-1,'parts':[{'start':12,'end':16,'strand':-1},{'start':0,'end':4,'strand':-1,'start_fuzzy':'BeforePosition'}]}
    r=resolve_rna_expression_sequence(seq,molecule_type=MoleculeType.DNA,features=[feature],orientation=RNA_INPUT_ORIENTATIONS[3])
    assert r['dna_insert']=='AAAATTTT' and r['partial']
    assert r['source_coordinates_0b']==[15,14,13,12,3,2,1,0]


def test_opposite_promoter_and_absent_termination_do_not_pass():
    cassette=assemble_rna_expression_cassette(name='RNA',rna_sequence='ACCGTTAGGCTA',component_sequences={},required_components=[])
    cassette.annotations['intended_rna_transcript']=cassette.sequence.replace('T','U')
    result=ConstructResult(True,'sequence', 'A'*30+cassette.sequence+'C'*30,features=[{'type':'promoter','start':5,'end':15,'strand':-1,'label':'opposite'}])
    rows={r['Check']:r for r in validate_rna_construct(result,cassette)}
    assert rows['Promoter orientation']['Result']=='FAIL'
    assert rows['Terminator orientation']['Result']=='UNVERIFIED'
    assert rows['Terminal stop codon']['Result']=='NOT APPLICABLE'


def test_linked_dna_is_exact_and_motif_coordinates_are_visible():
    protein='MNNSTAGLAKDEL'
    result=analyze_expression_hosts(protein,domain='eukaryotic',origin='Mammalian',host='CHO',goal='Native-like processing / localization',require_native_glycosylation=True)
    assert len(result['host_comparison'])==9
    assert any(r['Sequence']=='KDEL' and r['Region']=='C-terminal' for r in result['regions'])
    design=design_dna_from_protein(protein,host='CHO')
    linked=analyze_coding_dna(protein,design['sequence'],regions=result['regions'])
    for region in linked['protein_regions_with_dna']:
        assert str(Seq(region['Coding DNA']).translate())==region['Sequence']
    with pytest.raises(ValueError,match='match'):
        analyze_coding_dna(protein,design['sequence'].replace('ATG','GCG',1))


def test_design_respects_selected_region_and_alternate_genetic_code():
    result=design_dna_from_protein('MAGWACDE',host='CHO',genetic_code=2,start_aa=3,end_aa=7,add_initiator_m=True)
    assert result['protein']=='MGWACD' and result['initiator_added']
    assert str(Seq(result['sequence']).translate(table=2)).removesuffix('*')==result['protein']
    assert result['source_region_1b']==[3,7]


def test_evidence_requires_identity_provenance_and_completed_state():
    seq='MNNSTAGLAKDEL';data=evidence_template(seq,'protein')
    data['method_version']='6.0';data['hits']=[{'start':0,'end':3,'type':'signal_peptide','label':'model signal'}]
    with pytest.raises(ValueError,match='Unrun'): load_evidence(data,seq,'protein')
    data['run_status']='completed';loaded=load_evidence(data,seq,'protein')
    assert loaded['hits'][0]['sequence']=='MNN'
    with pytest.raises(ValueError,match='SHA256'): load_evidence(data,seq+'A','protein')
    data['hits'][0]['end']=100
    with pytest.raises(ValueError,match='outside'): load_evidence(data,seq,'protein')


def test_rna_native_table_imports_keep_threshold_flags():
    seq='ACGT'*30
    text='SSU RF00177 target - cm 1 100 3 102 + no 1 0.50 0.0 50.0 1e-9 ! Small subunit'
    result=infernal_tblout(text,seq,sequence_id='target',program='cmscan',version='1.1.5',database_release='15.0',family_classes={'RF00177':{'rna_class':'rRNA','subtype':'16S'}})
    assert result['hits'][0]['start']==2 and result['hits'][0]['included']
    trna=trnascan_table('target 1 10 90 Lys TTT 0 0 51.2 pseudo',seq,sequence_id='target',version='2.0',taxonomic_mode='bacterial',database_release='provided')
    assert not trna['hits'][0]['included']


def test_folding_failure_statuses_are_distinct(monkeypatch):
    assert fold_rna('A'*1501)['status']=='not_run'
    assert fold_rna('ACGN')['status']=='failed'
    def timeout(*args,**kwargs): raise subprocess.TimeoutExpired('worker',1)
    monkeypatch.setattr(subprocess,'run',timeout)
    assert fold_rna('ACGU')['status']=='timed_out'


def test_full_tailed_oligo_limit_and_conditions():
    r=full_oligo_structures('ACGT'*18)
    assert r['hairpin']['status']=='not_run' and r['hairpin']['tm_c'] is None
    assert r['conditions']['monovalent_mm']==50.0
    r=full_oligo_structures('ACGT'*5)
    assert r['hairpin']['status']=='completed'


def test_sanger_grouped_indel_and_quality():
    ref=dna(250);read=ref[:100]+ref[101:]
    reads=[align_sanger_read(ref,'clone__READ__'+str(i),read) for i in (1,2)]
    result=clone_level_results(ref,reads,20,230,min_support=2)
    assert len(result)==1 and result[0]['Result']=='FAIL'
    assert len(result[0]['_consensus'])==249
    bad=align_sanger_read(ref,'low',ref,qualities=[5]*len(ref))
    assert not bad.base_calls


def test_recoded_cds_phase_and_selenocysteine_exception():
    seq='AATGTGATAA';f={'start':0,'end':10,'strand':1,'qualifiers':{'codon_start':['2'],'transl_except':['(pos:5..7,aa:Sec)'],'translation':['MU']}}
    candidate=annotated_cds(seq,f);protein,checks=translate_annotated_cds(candidate)
    assert protein=='MU*' and checks['translation_check']=='PASS'
    candidate['translation_table']=2
    with pytest.raises(ValueError,match='override'): translate_annotated_cds(candidate,genetic_code=1)


def test_explicit_transcript_imports_and_phase_conflict():
    text='chr1\tsrc\tCDS\t1\t4\t.\t+\t0\tParent=tx\nchr1\tsrc\tCDS\t10\t14\t.\t+\t2\tParent=tx'
    r=import_transcript_annotations(text,format='GFF3',sequence_id='chr1',sequence_length=20)
    assert len(r['features'])==1 and len(r['features'][0]['parts'])==2
    with pytest.raises(ValueError,match='phase'): import_transcript_annotations(text.replace('\t+\t2\t','\t+\t0\t'),format='GFF3',sequence_id='chr1',sequence_length=20)
    gp='tx\tchr1\t+\t0\t20\t0\t20\t2\t0,10,\t5,20,'
    assert import_transcript_annotations(gp,format='genePred',sequence_id='chr1',sequence_length=20)['features']


def test_partial_transcript_blocks_never_invent_deleted_cds():
    exon1='ATG'+'AAC'*9;exon2='CCT'*10+'TAA'
    genome=SequenceDocument('locus',exon1+'GT'+'T'*30+'AG'+exon2,MoleculeType.DNA)
    transcript=SequenceDocument('tx',exon1+'GGGGG'+exon2,MoleculeType.DNA)
    model=align_transcript_to_genome(genome,transcript,minimum_block_nt=9)
    assert not model['complete_transcript_reconstruction'] and model['unmatched_transcript_nt']>0
    result=inspect_eukaryotic_sequence(genome,input_type=TRANSCRIPT_ALIGNMENT_INPUT_TYPE,host_profile='HEK293',transcript_document=transcript)
    assert not result.results['cds_candidates']
