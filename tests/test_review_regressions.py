"""Executed counterexamples from the scientific review; synthetic, not benchmarks."""
import random

import pytest

from cloneone.core.contracts import MoleculeType, SequenceDocument
from cloneone.legacy.cloning_tools import gibson_design, golden_gate_design, homology_design
from cloneone.legacy.expression_tools import find_sites
from cloneone.legacy.restriction_tools import restriction_sites
from cloneone.legacy.sanger_tools import (
    align_sanger_read,
    clone_level_results,
    consensus_from_alignments,
)
from cloneone.services.eukaryotic_analysis import (
    _annotated_cds_candidates,
    translate_eukaryotic_candidate,
)
from cloneone.services.protein_analysis import calculate_protein_properties
from cloneone.services.protein_profiling import profile_protein_expression
from cloneone.services.rna_analysis import (
    EUKARYOTIC_DOMAIN,
    PROKARYOTIC_DOMAIN,
    classify_rna_sequence,
)
from cloneone.services.rna_expression import (
    RNA_INPUT_ORIENTATIONS,
    RNAExpressionRequest,
    plan_rna_expression,
    resolve_rna_expression_sequence,
)


def test_label_is_not_database_evidence_and_cds_is_not_trna():
    for doc in [SequenceDocument('my_16S_rRNA_test', 'ACGT'*30, MoleculeType.DNA),
                SequenceDocument('gene', 'ACGT'*30, MoleculeType.DNA, features=[{'type':'CDS','label':'tyrosine--tRNA ligase','start':0,'end':120}])]:
        result = classify_rna_sequence(doc, domain=PROKARYOTIC_DOMAIN)
        assert not result.results['classification']['structural_rna_likely']
        assert all(x.kind.value != 'database_annotation' for x in result.evidence)


def test_u12_is_distinct_and_length_does_not_make_rrna():
    doc=SequenceDocument('input', 'ACGT'*30, MoleculeType.DNA, features=[{'type':'ncRNA','label':'U12 small nuclear RNA','start':0,'end':120,'strand':1}])
    assert classify_rna_sequence(doc, domain=EUKARYOTIC_DOMAIN).results['classification']['subtype'] == 'U12'
    doc=SequenceDocument('coding', 'AUG'+'GCU'*998+'UAA', MoleculeType.RNA)
    assert not classify_rna_sequence(doc,domain=PROKARYOTIC_DOMAIN).results['classification']['structural_rna_likely']


def test_rna_feature_extracted_and_unknown_strand_blocks():
    seq='AAAAACGTTGCACCCCCCCCC'
    result=resolve_rna_expression_sequence(seq,molecule_type=MoleculeType.DNA,orientation=RNA_INPUT_ORIENTATIONS[3],features=[{'type':'rRNA','start':4,'end':12,'strand':-1}])
    from Bio.Seq import Seq
    assert result['dna_insert'] == str(Seq(seq[4:12]).reverse_complement())
    with pytest.raises(ValueError, match='strand|annotation'):
        resolve_rna_expression_sequence(seq,molecule_type=MoleculeType.DNA,orientation=RNA_INPUT_ORIENTATIONS[3])


def test_mitochondrial_trna_and_vector_requirements():
    p=plan_rna_expression(RNAExpressionRequest(EUKARYOTIC_DOMAIN,'tRNA','Mitochondrial tRNA','HEK293T','Functional RNA expression'))
    assert 'mitochondrial' in p.results['polymerase'].lower()
    p=plan_rna_expression(RNAExpressionRequest(PROKARYOTIC_DOMAIN,'rRNA','16S','E. coli K-12 / MG1655','Produce RNA transcript'))
    assert all(x['required_for_expression'] for x in p.results['vector_requirements'])


@pytest.mark.parametrize('engine,key',[(gibson_design,'left_overlap'),(homology_design,'left_arm')])
def test_circular_overlap_at_origin(engine,key):
    result,_,_=engine('ACGTTGCA'*20,'ATGACCTAA',0,25)
    assert result.success and len(result.metadata[key])==25


def test_golden_gate_invalid_ends_fail():
    result=golden_gate_design('ACGT'*30,'ATGGGTCTCTAA',20,'NNNN','NNNN')
    assert not result.success


@pytest.mark.parametrize('engine',[calculate_protein_properties,lambda s:profile_protein_expression(s,domain='eukaryotic',origin='Mammalian',host='CHO')])
def test_internal_stop_is_not_deleted(engine):
    with pytest.raises(ValueError,match='[Ii]nternal stop'):
        engine('MK*AC')


def test_overlapping_glycosylation_sequons():
    r=profile_protein_expression('MNNSTAGLA',domain='eukaryotic',origin='Mammalian',host='CHO')
    assert r['features']['n_glycosylation_sequons']==[2,3]


def test_reverse_type_iis_recognition_and_expression_scanner():
    seq='A'*30+'GAGACC'+'C'*30
    assert restriction_sites(seq,'BsaI')==[30]
    assert any(row[0]=='BsaI' for row in find_sites(seq))


def test_sanger_indel_cannot_pass_and_uncovered_is_unknown():
    rng=random.Random(60421); ref=''.join(rng.choices('ACGT',k=600))
    a=align_sanger_read(ref,'clone01_F',ref[:300]+'A'+ref[300:])
    r=clone_level_results(ref,[a],100,500)[0]
    assert r['Result']!='PASS' and r['Confirmed changes']>=1
    assert a.identity<100
    assert consensus_from_alignments(ref,[])[0]=='N'*600


def test_no_positive_alignment_is_structured():
    a=align_sanger_read('A'*20,'no_match','C'*20)
    assert a.score==0 and a.aligned_length==0


@pytest.mark.parametrize('seq,qualifiers,expected',[
    ('AATGAAATAA',{'codon_start':['2'],'translation':['MK']},'MK*'),
    ('ATGTGATAA',{'transl_table':['2']},'MW*')])
def test_annotation_translation_qualifiers(seq,qualifiers,expected):
    doc=SequenceDocument('cds',seq,MoleculeType.DNA,features=[{'type':'CDS','start':0,'end':len(seq),'strand':1,'qualifiers':qualifiers}])
    candidate=_annotated_cds_candidates(doc,{'TAA','TAG','TGA'})[0]
    assert translate_eukaryotic_candidate(doc,candidate).sequence==expected
