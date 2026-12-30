"""Documented native file formats with synthetic, sequence-bound model output."""
import hashlib

import pytest

from cloneone.services.expression_host_analysis import analyze_expression_hosts
from cloneone.services.scientific_evidence import (
    evidence_template,
    interproscan_tsv,
    load_evidence,
    signalp_summary,
)


def test_signalp_summary_preserves_predicted_boundary_and_original_identity():
    sequence='MKKLLLLLLLAGASAQNNSTKDEL'
    text='target\tSP\t0.01\t0.99\t0.0\t0.0\t0.0\t0.0\tCS pos: 15-16. ASA-QN. Pr: 0.9'
    package=signalp_summary(text,sequence,sequence_id='target',version='6.0h',organism_mode='eukarya',run_sequence=sequence)
    hit=package['hits'][0]
    assert hit['sequence']==sequence[:15] and hit['predicted_mature_start_1b']==16
    profile=analyze_expression_hosts(sequence,domain='eukaryotic',origin='Mammalian',host='CHO',evidence=[package])
    assert any(r['Sequence']==sequence[:15] and 'Imported SignalP' in r['Evidence'] for r in profile['regions'])
    with pytest.raises(ValueError,match='match'):
        signalp_summary(text,sequence,sequence_id='target',version='6.0h',organism_mode='other',run_sequence='A'+sequence[1:])


def test_signalp_completed_no_signal_has_no_invented_region():
    sequence='MNNSTAGLAKDEL'
    text='p\tOTHER\t0.99\t0.01\t0\t0\t0\t0'
    package=signalp_summary(text,sequence,sequence_id='p',version='6.0h',organism_mode='eukarya',run_sequence=sequence)
    assert package['run_status']=='completed' and not package['hits']
    profile=analyze_expression_hosts(sequence,domain='eukaryotic',origin='Mammalian',host='CHO',evidence=[package])
    assert profile['model_run_summary'][0]['Reported prediction']=='OTHER'
    assert any(r['Candidate']=='SignalP reports no signal peptide' for r in profile['localization_candidates'])


def test_interproscan_uses_md5_length_and_half_open_coordinates():
    sequence='MNNSTAGLAKDEL'
    digest=hashlib.md5(sequence.encode(),usedforsecurity=False).hexdigest()
    text=f'p\t{digest}\t13\tPfam\tPF_TEST\tSynthetic signature\t3\t9\t1e-9\tT\t08-09-2026\t-'
    package=interproscan_tsv(text,sequence,sequence_id='p',version='5.test',database_release='synthetic')
    assert package['hits'][0]['sequence']=='NSTAGLA'
    with pytest.raises(ValueError,match='MD5'):
        interproscan_tsv(text,'A'+sequence[1:],sequence_id='p',version='5.test',database_release='synthetic')
    with pytest.raises(ValueError,match='absence'):
        interproscan_tsv(text,sequence,sequence_id='missing',version='5.test',database_release='synthetic')


def test_evidence_rejects_boolean_coordinates_and_wrong_molecule_method():
    seq='MNNSTAGLAKDEL'
    data=evidence_template(seq,'protein','SignalP')
    data.update(method_version='6.0',run_status='completed',hits=[{'start':True,'end':3,'type':'signal_peptide','label':'bad'}])
    with pytest.raises(ValueError,match='integer'): load_evidence(data,seq,'protein')
    data=evidence_template('ACGT','DNA','SignalP');data['method_version']='6.0'
    with pytest.raises(ValueError,match='molecule'): load_evidence(data,'ACGT','DNA')
