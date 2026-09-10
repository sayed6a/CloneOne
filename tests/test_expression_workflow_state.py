"""User-visible state transitions: stale results and downloads cannot survive edits."""
from streamlit.testing.v1 import AppTest
from cloneone.core.contracts import MoleculeType
from cloneone.services.sequence_io import document_from_sequence
from cloneone.ui.sequence_input import INPUT_DOCS_KEY
from cloneone.services.protein_dna_design import design_dna_from_protein


def rna_app():
    app=AppTest.from_string('''
from cloneone.ui.rna_tools import render_rna_expression_cloning_tool
render_rna_expression_cloning_tool()
''',default_timeout=25)
    doc=document_from_sequence('ATCGTTACGATCGGACTTGACTACGATCGATCGTACGATCGATCGTAGCTACGATCGATCGTA',name='RNA_input')
    app.session_state[INPUT_DOCS_KEY]=[doc]
    app.run();assert not app.exception
    return app


def finalize(app):
    app.button(key='rna_expression_plan_run_v130').click().run()
    assert not app.exception
    app.button(key='rna_expression_cassette_build_v130').click().run()
    assert not app.exception
    assert 'rna_expression_cassette_v130' in app.session_state


def test_rna_changes_invalidate_entire_downstream_chain():
    app=rna_app();finalize(app)
    app.selectbox(key='rna_expression_host_v130').set_value('E. coli BL21(DE3)').run()
    assert not app.exception and 'rna_expression_plan_v130' not in app.session_state and 'rna_expression_cassette_v130' not in app.session_state
    finalize(app)
    app.session_state[INPUT_DOCS_KEY]=[document_from_sequence('ACGTTGCA'*16,name='replacement')]
    app.run();assert not app.exception
    assert 'rna_expression_plan_v130' not in app.session_state and 'rna_expression_cassette_v130' not in app.session_state


def test_rna_assembly_parameter_change_invalidates_result_and_primers():
    app=rna_app();finalize(app)
    app.text_area(key='rna_clone_vector_text_v130').set_value('CGTAACTGACCATGTTAGCT'*12).run()
    assert not app.exception
    app.selectbox(key='rna_clone_method_v131').set_value('Gibson Assembly').run()
    app.button(key='rna_clone_run_gibson_v131').click().run()
    assert not app.exception
    assert app.session_state['rna_clone_result_v131'].success
    assert len(app.session_state['rna_clone_primers_v131'])==4
    app.slider(key='rna_clone_gibson_overlap_v131').set_value(30).run()
    assert not app.exception and 'rna_clone_result_v131' not in app.session_state
    assert 'rna_clone_primers_v131' not in app.session_state


def test_protein_dna_design_handoff_and_host_state():
    app=AppTest.from_string('''
from cloneone.ui.protein_analysis import render_protein_analysis_tool
render_protein_analysis_tool(biological_domain='eukaryotic')
''',default_timeout=30)
    protein='MNNSTAGLAKDEL'
    doc=document_from_sequence(protein,name='test_protein',molecule_type=MoleculeType.PROTEIN)
    doc.annotations.update(coding_dna=design_dna_from_protein(protein,host='CHO')['sequence'],genetic_code=1)
    app.session_state[INPUT_DOCS_KEY]=[doc]
    app.run();assert not app.exception
    app.button(key='run_protein_analysis_v2180').click().run()
    assert not app.exception
    profile=app.session_state['protein_expression_profile_v1200']
    assert profile['dna_analysis']['translation_match']=='PASS'
    assert len(profile['host_comparison'])==9
    app.button(key='protein_design_run').click().run()
    assert not app.exception and app.session_state['protein_design_result']['translation_preserved']
    app.number_input(key='protein_design_start').set_value(2).run()
    assert not app.exception and 'protein_design_result' not in app.session_state
    app.button(key='protein_design_run').click().run()
    app.button(key='protein_design_handoff').click().run()
    assert not app.exception
    assert app.session_state['workflow_tabs']=='GOI Cloning Tool'
    assert app.session_state['insert_sequence_input']


def test_protein_context_change_discards_old_profile():
    app=AppTest.from_string('''
from cloneone.ui.protein_analysis import render_protein_analysis_tool
render_protein_analysis_tool()
''',default_timeout=25)
    app.session_state[INPUT_DOCS_KEY]=[document_from_sequence('MNNSTAGLAKDEL',name='test',molecule_type=MoleculeType.PROTEIN)]
    app.run();app.button(key='run_protein_analysis_v2180').click().run()
    assert not app.exception and 'protein_expression_profile_v1200' in app.session_state
    app.selectbox(key='protein_profile_host_prokaryotic_v1200').set_value('E. coli K-12').run()
    assert not app.exception and 'protein_expression_profile_v1200' not in app.session_state


def test_goi_host_change_invalidates_existing_design_and_cloning_result():
    from pathlib import Path
    app=AppTest.from_file(Path(__file__).resolve().parents[1]/'cloneone/ui/workbench.py',default_timeout=30)
    app.session_state['workflow_tabs']='GOI Optimization Tool'
    app.session_state['expr_cds']='>candidate [organism=Escherichia coli]\nATG'+'GCT'*12+'TAA'
    app.run();assert not app.exception
    app.button(key='run_expression_v210').click().run()
    assert not app.exception and 'expr_opt_v22' in app.session_state
    app.session_state['construct']={'sequence':app.session_state['expr_opt_v22'].optimized}
    app.selectbox(key='expr_host_v22').set_value('E. coli K-12').run()
    assert not app.exception
    assert 'expr_opt_v22' not in app.session_state and 'expr_design_v22' not in app.session_state
    assert 'construct' not in app.session_state
