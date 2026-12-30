import hashlib
import json
from copy import deepcopy
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pytest
from Bio.Seq import Seq
from streamlit.testing.v1 import AppTest

from cloneone.services.analysis_identity import fingerprint
from cloneone.services.expression import ExpressionDesignRequest, run_expression_design
from cloneone.services.expression_hosts import resolve_host
from cloneone.services.protein_dna_design import design_dna_from_protein
from cloneone.services.scientific_evidence import hmmer_domtblout


@pytest.mark.parametrize('program',['hmmscan','hmmsearch'])
def test_hmmer_domain_alignment_is_bound_to_the_correct_protein_side(program):
    seq='M'+'A'*99
    left='Domain PF00001.5 80';right='protein - 100'
    if program=='hmmsearch': left,right=right,left
    row=f'{left} {right} 1e-15 55 0 1 1 2e-14 3e-12 45 0 5 65 11 71 9 74 0.95 Description'
    data=hmmer_domtblout(row,seq,sequence_id='protein',program=program,version='3.3.2',
        database_release='37.0',run_sequence=seq)
    hit=data['hits'][0]
    assert (hit['start'],hit['end'])==(10,71)
    assert hit['sequence']==seq[10:71]
    assert hit['envelope_coordinates_0b']==[8,74]
    assert hit['hmm_coordinates_1b']==[5,65]
    assert hit['evalue']==3e-12 and hit['conditional_evalue']==2e-14
    assert hit['passes_review_threshold'] is True
    assert 'not a Pfam gathering cutoff' in data['settings']['threshold_scope']
    with pytest.raises(ValueError,match='original input'):
        hmmer_domtblout(row,seq,sequence_id='protein',program=program,version='3.3.2',database_release='37.0',run_sequence='V'+seq[1:])
    with pytest.raises(ValueError,match='No matching'):
        hmmer_domtblout(row,seq,sequence_id='missing',program=program,version='3.3.2',database_release='37.0',run_sequence=seq)


def test_custom_host_identity_survives_protein_to_cloning_handoff():
    taxonomy={'scientific_name':'Homo sapiens','lineage':['Eukaryota','Mammalia'],'genetic_code':1,'taxid':'9606'}
    recipient=resolve_host('My human cell line','eukaryotic',taxonomy=taxonomy)
    result=design_dna_from_protein('MGSAK',host=recipient['name'])
    result.update(recipient=recipient,parent_analysis_fingerprint='test-input')
    app=AppTest.from_string('''
from cloneone.ui.i18n import st
from cloneone.ui.protein_expression_panels import _handoff_dna
from cloneone.ui.host_selection import recipient_selector
st.button('Transfer',key='transfer',on_click=_handoff_dna,args=(st.session_state['result'],'candidate'))
recipient=recipient_selector('expr_recipient',host_key='expr_host_v22')
st.session_state['checked_recipient']=recipient
''',default_timeout=20)
    app.session_state['result']=result
    app.run();app.button(key='transfer').click().run()
    assert not app.exception
    checked=app.session_state['checked_recipient']
    assert checked['name']=='My human cell line' and checked['taxonomy']['taxid']=='9606'
    assert checked['profile']=='HEK293'
    app.text_input(key='expr_recipient_custom_name').set_value('Different cells').run()
    assert app.session_state['checked_recipient']['status']=='unresolved'


def test_goi_report_uses_gene_organism_and_recipient_findings():
    from cloneone.legacy.expression_report import build_expression_package
    dna='ATG'+'GCT'*12+'TAA'
    record={'name':'fimH','sequence':dna,'annotations':{'organism':'Escherichia coli'},'features':[]}
    result=run_expression_design(ExpressionDesignRequest(dna,'Bacterium','Komagataella phaffii','Komagataella phaffii',source_record=record))
    assert any(r['Rule']=='YEAST_PROCESSING' for r in result.assessment['recipient_analysis'])
    payload=build_expression_package('test',dna,'Komagataella phaffii',result.design,result.optimization,result.assessment,[],[])
    with ZipFile(BytesIO(payload)) as archive:
        text=archive.read('CloneOne_expression_DNA.fasta').decode()
        assert '>fimH_final_optimized_CDS [organism=Escherichia coli]' in text
        summary=json.loads(archive.read('CloneOne_expression_summary.json'))
        assert summary['assessment']['recipient_analysis']


def test_translation_templates_do_not_change_inserted_user_data(monkeypatch):
    from cloneone.ui import i18n
    monkeypatch.setattr(i18n,'_catalog',lambda language:{'Input name: {p0}; organism: {p1}':'Name: {p0}; Organismus: {p1}'})
    i18n._templates.cache_clear()
    try:
        assert i18n.translate('Input name: User {p1}; organism: E. coli','de')=='Name: User {p1}; Organismus: E. coli'
    finally: i18n._templates.cache_clear()


def test_display_translation_preserves_sequence_names_in_tables_and_metrics(monkeypatch):
    import pandas as pd

    from cloneone.ui import i18n
    monkeypatch.setattr(i18n._st,'session_state',{'cloneone_language':'de'})
    table=i18n._table(pd.DataFrame([{'Sequence name':'Home','Organism':'Tools','Interpretation':'Forward'}]))
    assert table.iloc[0,0]=='Home' and table.iloc[0,1]=='Tools'
    seen={}
    class Target:
        def metric(self,label,value):seen.update(label=label,value=value)
    i18n._UI(Target()).metric('Sequence name','Home')
    assert seen['value']=='Home' and seen['label']!='Sequence name'
