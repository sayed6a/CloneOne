import pytest
from Bio.Seq import Seq

from cloneone.core.contracts import MoleculeType
from cloneone.services.eukaryotic_analysis import analyze_protein_targeting
from cloneone.services.expression import ExpressionDesignRequest, run_expression_design
from cloneone.services.expression_host_analysis import analyze_expression_hosts
from cloneone.services.expression_hosts import host_choices, resolve_host
from cloneone.services.expression_preflight import inspect_expression_input
from cloneone.services.protein_profiling import profile_protein_expression
from cloneone.services.sequence_io import document_from_sequence


def test_host_hierarchy_and_explicit_surrogates():
    assert 'E. coli K-12' in host_choices('prokaryotic')
    assert 'CHO' not in host_choices('prokaryotic')
    assert 'Zebrafish (Danio rerio)' in host_choices('eukaryotic')
    rosetta=resolve_host('Rosetta(DE3)','prokaryotic')
    assert rosetta['profile']=='E. coli BL21(DE3)'
    assert rosetta['profile_kind']=='surrogate heuristic preset'
    assert 'tRNA' in rosetta['note']
    assert resolve_host('Bacillus subtilis')['profile']==''
    assert resolve_host('unknown isolate 17')['status']=='unresolved'
    with pytest.raises(ValueError,match='conflicts'):
        resolve_host('CHO','prokaryotic')


def test_taxonomy_match_cannot_silently_choose_between_strain_tables():
    taxonomy={'scientific_name':'Escherichia coli new strain','taxid':'test',
        'lineage':['Bacteria','Escherichia','Escherichia coli'],'genetic_code':11}
    resolved=resolve_host('custom strain',taxonomy=taxonomy)
    assert resolved['status']=='resolved' and resolved['group']=='Bacterium'
    assert resolved['profile']==''
    human=dict(taxonomy,scientific_name='Homo sapiens',lineage=['Eukaryota','Mammalia'],genetic_code=1)
    resolved=resolve_host('custom human cell line',taxonomy=human)
    assert resolved['profile']=='HEK293' and 'surrogate' in resolved['profile_kind']
    assert resolved['taxonomy']['scientific_name']=='Homo sapiens'


def test_service_rejects_unvalidated_or_mismatched_recipient():
    with pytest.raises(ValueError,match='Validate'):
        run_expression_design(ExpressionDesignRequest('ATGGAATAG','Bacterium','mystery cells','E. coli BL21(DE3)'))
    with pytest.raises(ValueError,match='does not match'):
        run_expression_design(ExpressionDesignRequest('ATGGAATAG','Bacterium','Bacillus subtilis','E. coli BL21(DE3)'))


@pytest.mark.parametrize('start',['ATG','GTG','TTG'])
def test_constraints_mode_preserves_protein_and_initiator(start):
    dna=start+'GAA'+'TTC'+'GCT'*8+'TAA'
    result=run_expression_design(ExpressionDesignRequest(dna,'Bacterium','Bacillus subtilis','',avoid_sites=['EcoRI']))
    assert result.optimization.optimized[:3]==start
    assert str(Seq(result.optimization.optimized).translate())==str(Seq(dna).translate())
    assert 'GAATTC' not in result.optimization.optimized
    assert result.optimization.preference_available is False
    assert result.preflight['recipient']['profile']==''


def test_genomic_introns_block_before_codon_rewriting():
    dna='ATG'+'GCT'*12+'TAA'
    record={'sequence':dna,'features':[{'type':'CDS','parts':[{'start':0,'end':9},{'start':15,'end':len(dna)}]}]}
    result=inspect_expression_input(dna,donor_group='Bacterium',recipient=resolve_host('CHO'),source_record=record)
    assert result['status']=='BLOCKED'
    assert any('Eukaryotic Analysis' in b for b in result['blockers'])


def test_weak_motif_does_not_assert_intron_or_source_taxon():
    dna='ATG'+'CAGGTAAGT'+'GCT'*12+'TAA'
    result=inspect_expression_input(dna,donor_group='Bacterium',recipient=resolve_host('CHO'))
    assert not result['blockers']
    assert any('do not prove' in f['Interpretation'] for f in result['findings'])


def test_protein_tabs_agree_on_overlapping_sequons_and_tm_regions():
    seq='MNNST'+'L'*22+'AKDEL'
    shared=profile_protein_expression(seq,domain='prokaryotic',origin='Unknown',host='E. coli BL21(DE3)')
    doc=document_from_sequence(seq,name='test',molecule_type=MoleculeType.PROTEIN)
    other=analyze_protein_targeting(doc,host_profile='HEK293').results['findings']
    assert [r['ui_start'] for r in other if r['type']=='N-linked glycosylation sequon']==shared['features']['n_glycosylation_sequons']
    assert [(r['ui_start'],r['ui_end']) for r in other if 'hydrophobic' in r['type'].lower()]==[(r['start'],r['end']) for r in shared['features']['tm_candidates']]


def test_existing_exact_fusion_component_is_not_duplicated():
    dna='ATG'+'GCT'*9+'CAT'*6+'TAA'
    req=ExpressionDesignRequest(dna,'Bacterium','E. coli BL21(DE3)','E. coli BL21(DE3)',
        codon_strategy='No codon changes',c_components=[{'name':'His6'}],native_stop_action='Remove native stop')
    out=run_expression_design(req)
    assert out.optimization.protein.count('HHHHHH')==1
    assert any('no duplicate' in w for w in out.optimization.warnings)


def test_cross_host_signal_and_cell_wall_context_are_actual_findings():
    seq='MKK'+'L'*20+'AQAD'+'GAS'*30+'LPATG'+'L'*21+'KKRK'
    out=analyze_expression_hosts(seq,domain='prokaryotic',origin='Bacterial',host='Komagataella phaffii',
        recipient=resolve_host('Komagataella phaffii'))
    assert any(r['Rule']=='PROK_TO_EUK' for r in out['recipient_analysis'])
    assert any(r['Feature']=='Cell-wall sorting signal candidate' for r in out['regions'])
    assert any('Kex2' in r['Action'] for r in out['recipient_analysis'])


def test_legacy_protein_properties_no_longer_deletes_internal_stops():
    from cloneone.legacy.expression_tools import protein_properties
    with pytest.raises(ValueError,match='Internal stop'):
        protein_properties('MK*AC')


def test_existing_n_terminal_histidine_tag_after_initiator_is_not_repeated():
    dna='ATG'+'CAT'*6+'GCT'*9+'TAA'
    req=ExpressionDesignRequest(dna,'Bacterium','E. coli BL21(DE3)','E. coli BL21(DE3)',
        codon_strategy='No codon changes',n_components=[{'name':'His6'}])
    out=run_expression_design(req)
    assert out.optimization.protein.count('HHHHHH')==1
    assert any('no duplicate' in w for w in out.optimization.warnings)


def test_custom_eukaryote_is_not_given_bacterial_context_rules():
    taxonomy={'scientific_name':'Arabidopsis thaliana','taxid':'3702','lineage':['Eukaryota','Viridiplantae'],'genetic_code':1}
    host=resolve_host('custom plant cells','eukaryotic',taxonomy=taxonomy)
    result=analyze_expression_hosts('MGAAGSAK',domain='eukaryotic',origin='Plant',host=host['name'],recipient=host)
    rules={r['Rule'] for r in result['recipient_analysis']}
    assert 'OTHER_EUK_CONTEXT' in rules and 'BACTERIAL_CONTEXT' not in rules


def test_dna_design_uses_validated_custom_surrogate_and_code():
    from cloneone.services.protein_dna_design import design_dna_from_protein
    taxonomy={'scientific_name':'Homo sapiens','taxid':'9606','lineage':['Eukaryota','Mammalia'],'genetic_code':1}
    host=resolve_host('custom human cells','eukaryotic',taxonomy=taxonomy)
    result=design_dna_from_protein('MGAAGSAK',host=host['name'],recipient_context=host)
    assert result['codon_profile']=='HEK293' and 'surrogate' in result['codon_basis_detail']
    with pytest.raises(ValueError,match='genetic code conflicts'):
        design_dna_from_protein('MGAAGSAK',host=host['name'],genetic_code=2,recipient_context=host)
