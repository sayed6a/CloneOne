"""User-visible state transitions: stale results and downloads cannot survive edits."""
from streamlit.testing.v1 import AppTest

from cloneone.core.contracts import MoleculeType
from cloneone.services.protein_dna_design import design_dna_from_protein
from cloneone.services.sequence_io import document_from_sequence
from cloneone.ui.sequence_input import INPUT_DOCS_KEY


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
    app.button(key='rna_assembly_ligate').click().run()
    assert not app.exception
    assert app.session_state['rna_clone_result_v131'].success
    assert len(app.session_state['rna_clone_primers_v131'])==4
    app.button(key='rna_final_back').click().run()
    assert not app.exception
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


def test_rna_taxon_is_first_and_recipient_is_independent_without_cds_screen():
    app=rna_app()
    assert app.selectbox[0].label=='RNA source taxon'
    assert app.selectbox[1].label=='RNA category'
    app.selectbox(key='rna_expression_source_taxon').set_value('Bacteria').run()
    assert 'snRNA' not in app.selectbox(key='rna_expression_class_v130').options
    app.radio(key='rna_recipient_system').set_value('eukaryotic').run()
    assert not app.exception
    assert app.selectbox(key='rna_expression_source_taxon').value=='Bacteria'
    assert 'HEK293T' in app.selectbox(key='rna_expression_host_v130').options
    assert not any(x.label=='CDS orientation evidence' for x in app.expander)
    finalize(app)
    assert app.session_state['rna_expression_cassette_v130'].name=='RNA_input'
    assert not any(x.label=='RNA cassette name' for x in app.text_input)
    assert not app.tabs
    # The provenance record is offered as soon as the plan exists, by owner
    # decision; no *result* download may appear at this stage, which is what
    # this assertion was always for.
    assert [b.label for b in app.get('download_button')] == ['Download provenance record (JSON)']


def _restriction_app(single=False):
    app=rna_app();finalize(app)
    vector='GCTAGCTGACTGACGTACGTAGCTAGCTGACGATC'+'GAATTC'+'ATCGTACGATGCTAGCTAGC'+'CTCGAG'+'AGTGCATCGACTAGCTGATGCATGCTAGCTGACTGACGTACGAT'
    app.text_area(key='rna_clone_vector_text_v130').set_value(vector).run()
    if single:
        app.radio(key='rna_clone_restriction_mode_v131').set_value('Single digest — non-directional').run()
        app.selectbox(key='rna_clone_single_enzyme_v131').set_value('EcoRI').run()
    else:
        app.selectbox(key='rna_clone_left_enzyme_v131').set_value('EcoRI').run()
    assert not app.exception
    app.button(key='rna_clone_prepare_insert_v131').click().run()
    assert not app.exception
    assert app.session_state['rna_clone_prepared_check_v131'].valid
    return app


def test_restriction_stages_are_downward_and_only_selected_sites_are_shown():
    for single in (False,True):
        app=_restriction_app(single)
        assert not app.tabs
        assert len([x for x in app.radio if x.label=='Restriction-cloning mode'])==1
        labels=[x.label for x in app.get('download_button')]
        # The provenance record rides along from the cassette stage onwards, by
        # owner decision. The staged result downloads below are unchanged.
        assert labels==['Download FASTA','Download provenance record (JSON)']
        assert not any('Detected commercial restriction' in x.label for x in app.expander)
        frame=next(x.value for x in app.dataframe if 'Recognition sequence' in x.value.columns)
        assert set(frame.Enzyme)==({'EcoRI'} if single else {'EcoRI','XhoI'})
        assert not any(x.label=='Vector record' for x in app.selectbox)
        markup=[x.value for x in app.markdown]
        summary=max(i for i,x in enumerate(markup) if 'Input summary' in x)
        promoter=next(i for i,x in enumerate(markup) if 'Predicted promoter and terminator' in x)
        assert summary<promoter
        app.button(key='rna_clone_digest_v131_button').click().run()
        assert not app.exception and app.session_state['rna_clone_digest_v131'].success
        labels=[x.label for x in app.get('download_button')]
        assert set(labels)=={'Download FASTA','Download vector-fragment FASTA',
                             'Download digested RNA-cassette FASTA',
                             'Download provenance record (JSON)'}
        cassette=app.session_state['rna_expression_cassette_v130'].sequence
        prepared=app.session_state['rna_clone_prepared_insert_v131']
        app.button(key='rna_clone_ligate_v131').click().run()
        assert not app.exception
        assert app.session_state['workflow_tabs']=='RNA Final Construct Validation'
        assert app.session_state['review_construct_v29'].sequence==app.session_state['rna_clone_result_v131'].sequence
        assert cassette in app.session_state['review_construct_v29'].sequence
        assert not app.tabs
        assert not any(x.label=='Reading frame' for x in app.selectbox)
        app.button(key='rna_final_back').click().run()
        assert not app.exception
        assert app.session_state['rna_clone_prepared_insert_v131']==prepared
        assert app.session_state['rna_clone_digest_v131'].success
        assert app.session_state['rna_expression_cassette_v130'].name=='RNA_input'
        assert app.session_state['rna_expression_host_v130']=='E. coli K-12'
        if not single:
            app.selectbox(key='rna_clone_left_enzyme_v131').set_value('BamHI').run()
            assert not app.exception
            assert 'rna_clone_prepared_insert_v131' not in app.session_state
            assert 'rna_clone_result_v131' not in app.session_state
            assert 'rna_workflow_final_source' not in app.session_state


def test_rna_final_edit_refresh_exports_and_return_keep_latest_construct():
    app=_restriction_app()
    app.button(key='rna_clone_digest_v131_button').click().run()
    app.button(key='rna_clone_ligate_v131').click().run()
    assert not app.exception
    before=app.session_state['review_construct_v29'].sequence
    updated='T'+before
    app.text_area(key='review_final_dna_editor').set_value(updated).run()
    assert not app.exception
    assert app.session_state['review_translation_stale_v29']
    assert not app.get('download_button')
    app.button(key='review_update_translation_v29').click().run()
    assert not app.exception and app.session_state['review_translation_snapshot_v29']==updated
    app.checkbox[0].check().run()
    assert {x.label for x in app.get('download_button')}=={'Updated sequence (.fasta)','GenBank (.gb)','Illustration (.tiff)'}
    app.button(key='rna_final_back').click().run()
    app.button(key='rna_to_final').click().run()
    assert not app.exception and app.session_state['review_construct_v29'].sequence==updated
    assert ''.join(app.text_area(key='review_final_dna_editor').value.split())==updated
    assert not app.session_state['review_translation_stale_v29']


def test_direct_rna_final_input_and_real_workbench_navigation():
    from pathlib import Path
    app=AppTest.from_file(Path(__file__).resolve().parents[1]/'cloneone/ui/workbench.py',default_timeout=30)
    app.session_state['workflow_tabs']='RNA Final Construct Validation'
    app.run();assert not app.exception
    nav=[x for x in app.sidebar.button if x.label=='Final Construct Validation']
    assert len(nav)==2
    app.text_area(key='rna_final_paste').set_value('>uploaded_RNA_construct\nGGTACGATCGTACGATCCGTTAGCAT').run()
    app.button(key='rna_final_load').click().run()
    assert not app.exception
    assert app.session_state['review_construct_v29'].metadata['review_kind']=='rna'
    assert app.session_state['review_construct_name_v2150']=='uploaded_RNA_construct'
    checks=next(x.value for x in app.dataframe if 'Check' in x.value.columns)
    assert checks.set_index('Check').loc['RNA location and orientation','Result']=='UNVERIFIED'
    assert not any(x.label=='Reading frame' for x in app.selectbox)


def test_rna_rough_and_final_maps_use_real_600_dpi_tiff_for_both_topologies():
    from io import BytesIO

    from PIL import Image
    app=_restriction_app()
    app.button(key='rna_clone_digest_v131_button').click().run()
    app.button(key='rna_clone_ligate_v131').click().run()
    app.button(key='rna_final_back').click().run()
    app.button(key='rna_rough_generate').click().run()
    assert not app.exception
    rough=app.session_state['rna_workflow_rough_map'][1]
    with Image.open(BytesIO(rough['tiff'])) as raster,Image.open(BytesIO(rough['preview_png'])) as preview:
        assert raster.format=='TIFF' and round(raster.info['dpi'][0])==600
        assert raster.convert('RGB').tobytes()==preview.convert('RGB').tobytes()
    assert any(x.label=='Download rough circular construct TIFF' for x in app.get('download_button'))
    app.button(key='rna_to_final').click().run()
    for topology in ('Circular','Linear'):
        app.radio(key='review_map_topology_v29').set_value(topology).run()
        app.checkbox[0].check().run()
        app.button(key='review_final_generate_map').click().run()
        assert not app.exception
        final=app.session_state['review_final_map_result'][1]
        with Image.open(BytesIO(final['tiff'])) as raster,Image.open(BytesIO(final['preview_png'])) as preview:
            assert raster.format=='TIFF' and round(raster.info['dpi'][0])==600
            assert raster.convert('RGB').tobytes()==preview.convert('RGB').tobytes()
        assert not any('PNG' in x.label or 'CSV' in x.label or 'JSON' in x.label for x in app.get('download_button'))
        assert next(x for x in app.get('download_button') if x.label=='Illustration (.tiff)').disabled is False


def test_rna_tools_window_entry_keeps_the_existing_ligation_and_review():
    from pathlib import Path
    app=AppTest.from_file(Path(__file__).resolve().parents[1]/'cloneone/ui/workbench.py',default_timeout=30)
    app.session_state['workflow_tabs']='RNA Final Construct Validation'
    app.run();app.text_area(key='rna_final_paste').set_value('>retained\nGACGTACGATCGTAGCA').run()
    app.button(key='rna_final_load').click().run()
    assert not app.exception
    before=app.session_state['review_construct_v29'].sequence
    # Actual showcase entry callback must not invoke the old clear-all path for RNA.
    callback=AppTest.from_string('''
from cloneone.ui.showcase import _open_tools
from cloneone.ui.rna_tools import render_rna_final_construct_validation
_open_tools('cloning','RNA Final Construct Validation')
render_rna_final_construct_validation()
''',default_timeout=30)
    for key,value in app.session_state.items():
        if key.startswith(('review_','rna_workflow_','construct_review_')) and not key.startswith('review_final_goi_name_'):
            if not isinstance(value,bool) or key in ('review_translation_stale_v29','review_circular_v29'):
                callback.session_state[key]=value
    callback.run();assert not callback.exception
    assert callback.session_state['review_construct_v29'].sequence==before
    assert not any(x.label=='Paste RNA construct DNA or FASTA' for x in callback.text_area)


def test_rna_explicit_clear_allows_new_input_without_reloading_the_previous_ligation():
    app=_restriction_app()
    app.button(key='rna_clone_digest_v131_button').click().run()
    app.button(key='rna_clone_ligate_v131').click().run()
    app.button(key='rna_final_new_input').click().run()
    assert not app.exception
    assert 'review_construct_v29' not in app.session_state
    app.text_area(key='rna_final_paste').set_value('>new_upload\nGATCTAGCTAGTACGTAG').run()
    app.button(key='rna_final_load').click().run()
    assert not app.exception
    assert app.session_state['review_construct_v29'].sequence=='GATCTAGCTAGTACGTAG'
    assert app.session_state['review_construct_name_v2150']=='new_upload'


def test_rna_reset_drops_saved_review_and_cannot_restore_prepared_sequence():
    app=_restriction_app()
    app.button(key='rna_clone_digest_v131_button').click().run()
    app.button(key='rna_clone_ligate_v131').click().run()
    app.button(key='rna_final_back').click().run()
    app.button(key='rna_expression_reset_v130').click().run()
    assert not app.exception
    assert 'review_construct_v29' not in app.session_state
    assert 'rna_clone_prepared_insert_v131' not in app.session_state
    assert 'rna' not in app.session_state['construct_review_sessions']
    app.run()
    assert 'rna_clone_prepared_insert_v131' not in app.session_state


def test_legacy_unspecified_host_is_not_silently_assigned_a_cell_line():
    app=AppTest.from_string('from cloneone.ui.rna_tools import render_rna_expression_cloning_tool; render_rna_expression_cloning_tool()',default_timeout=25)
    app.session_state[INPUT_DOCS_KEY]=[document_from_sequence('ACGTAGCTACGATGACGTAC',name='legacy')]
    app.session_state['rna_expression_host_v130']='Other eukaryotic host'
    app.run();assert not app.exception
    assert app.selectbox(key='rna_expression_host_v130').value=='Custom expression host'
    assert app.radio(key='rna_recipient_system').value=='eukaryotic'
    assert app.button(key='rna_expression_plan_run_v130').disabled


def test_rna_evidence_template_is_inline_and_saved_import_survives_stage_navigation():
    import json

    from cloneone.services.scientific_evidence import evidence_template
    app=rna_app()
    sequence=app.session_state[INPUT_DOCS_KEY][0].sequence
    data=evidence_template(sequence,'DNA','Infernal')
    data.update(method_version='1.1.5',run_status='completed',database={'name':'Rfam','release':'15.0'},hits=[])
    app.session_state['rna_evidence_saved_output']=json.dumps(data).encode()
    app.run()
    app.button(key='rna_evidence_import').click().run()
    assert not app.exception and app.session_state['rna_evidence_data']['method']=='Infernal'
    app.checkbox(key='rna_evidence_prepare_template').check().run()
    assert not any('template' in x.label.lower() for x in app.get('download_button'))
    finalize(app)
    app.text_area(key='rna_clone_vector_text_v130').set_value('CGTAACTGACCATGTTAGCT'*12).run()
    app.selectbox(key='rna_clone_method_v131').set_value('Gibson Assembly').run()
    app.button(key='rna_clone_run_gibson_v131').click().run()
    app.button(key='rna_assembly_ligate').click().run()
    app.button(key='rna_final_back').click().run()
    assert not app.exception
    assert app.session_state['rna_evidence_data']['method']=='Infernal'
    assert 'rna_expression_cassette_v130' in app.session_state
