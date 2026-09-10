from pathlib import Path
from streamlit.testing.v1 import AppTest

APP='''
from cloneone.ui.final_construct_validation import initialize_review_state, render_final_construct_validation
from cloning_tools import ConstructResult
from cloneone.ui.i18n import st
if 'review_construct_v29' not in st.session_state:
    initialize_review_state(ConstructResult(True,'ligated','CCCATGAAAGCTTAAGGGAATTCCC','ATGAAAGCTTAA',3,15,[],[{'type':'CDS','label':'GOI','start':3,'end':15,'strand':1,'qualifiers':{'gene':['GOI']}}],{'goi_name':'GOI','topology':'circular'}))
st.session_state.setdefault('review_construct_name_v2150','Reviewed construct')
render_final_construct_validation()
'''


def test_ligated_dna_loads_once_and_translation_refresh_is_explicit():
    app=AppTest.from_string(APP,default_timeout=30).run()
    assert not app.exception
    assert [x.label for x in app.tabs]==['Manual Annotation','Add Features','Final vector map and illustrate']
    assert len(app.text_area)==1
    assert app.text_area[0].value=='CCCATGAAAGCTTAAGGGAATTCCC'
    original=app.session_state['review_translation_snapshot_v29']
    app.text_area(key='review_final_dna_editor').set_value('CTCCATGAAAGCTTAAGGGAATTCCC').run()
    assert not app.exception
    assert app.session_state['review_construct_v29'].sequence=='CTCCATGAAAGCTTAAGGGAATTCCC'
    assert app.session_state['review_translation_stale_v29'] is True
    assert app.session_state['review_translation_snapshot_v29']==original
    assert not app.get('download_button')
    app.button(key='review_update_translation_v29').click().run()
    assert not app.exception
    assert app.session_state['review_translation_stale_v29'] is False
    assert app.session_state['review_translation_snapshot_v29']=='CTCCATGAAAGCTTAAGGGAATTCCC'
    assert app.session_state['review_construct_v29'].features[0]['start']==4
    app.selectbox(key='review_frame_v29').set_value('-3').run()
    assert not app.exception and app.session_state['review_frame_v29']=='-3'
    assert app.session_state['review_translation_stale_v29'] is False


def test_restriction_selection_does_not_change_the_sequence_or_refresh_translation():
    app=AppTest.from_string(APP,default_timeout=30).run()
    before=app.session_state['review_translation_snapshot_v29']
    app.multiselect(key='review_final_enzymes').select('EcoRI').run()
    app.selectbox(key='review_final_site').set_value(0).run()
    assert not app.exception
    assert app.session_state['review_construct_v29'].sequence==before
    assert app.text_area[0].value==before
    html=' '.join(x.proto.srcdoc for x in app.get('iframe'))
    assert 'setSelectionRange' in html and 'EcoRI' in html and 'FFD18C' in html


def test_exports_only_fasta_genbank_tiff_and_edit_clears_the_map():
    app=AppTest.from_string(APP,default_timeout=30).run()
    app.selectbox(key='review_final_dpi').set_value(300).run()
    app.checkbox[0].check().run()
    app.button(key='review_final_generate_map').click().run()
    assert not app.exception
    assert [x.label for x in app.get('download_button')]==['Updated sequence (.fasta)','GenBank (.gb)','Illustration (.tiff)']
    assert app.session_state['review_final_map_result'][1]['tiff'].startswith((b'II',b'MM'))
    assert not app.get('download_button')[2].disabled
    app.radio(key='review_map_topology_v29').set_value('Linear').run()
    assert 'review_final_map_result' not in app.session_state
    app.checkbox[0].check().run()
    app.button(key='review_final_generate_map').click().run()
    assert not app.exception and app.session_state['review_circular_v29'] is False
    app.text_area(key='review_final_dna_editor').set_value('CTCCATGAAAGCTTAAGGGAATTCCC').run()
    assert not app.exception and 'review_final_map_result' not in app.session_state
    assert not app.get('download_button')
    app.button(key='review_undo_v29').click().run()
    assert app.session_state['review_construct_v29'].sequence=='CCCATGAAAGCTTAAGGGAATTCCC'
    assert app.session_state['review_translation_stale_v29'] is True


def test_invalid_dna_keeps_error_visible_and_blocks_exports():
    app=AppTest.from_string(APP,default_timeout=30).run()
    app.text_area(key='review_final_dna_editor').set_value('ATGX').run()
    app.button(key='review_update_translation_v29').click().run()
    assert not app.exception and app.error
    assert app.session_state['review_translation_stale_v29'] is True
    assert not app.get('download_button')


def test_actual_workbench_direct_input_has_no_initial_topology_selector():
    root=Path(__file__).resolve().parents[1]
    app=AppTest.from_file(root/'cloneone/ui/workbench.py',default_timeout=30)
    app.session_state['workflow_tabs']='Final Construct Validation'
    app.run()
    assert not app.exception
    assert 'review_paste_topology_v29' not in app.session_state
    app.text_area(key='review_paste_v29').set_value('>test_gene [organism=synthetic construct]\nATGAAAGCTTAA').run()
    app.button(key='load_uploaded_review_v29').click().run()
    assert not app.exception
    assert len(app.text_area)==1 and app.text_area[0].key=='review_final_dna_editor'
    assert app.text_area[0].value=='ATGAAAGCTTAA'
    assert app.session_state['review_construct_name_v2150']=='test_gene'


def test_annotation_form_coordinates_remain_valid_after_construct_shortens():
    app=AppTest.from_string(APP,default_timeout=30).run()
    app.number_input(key='review_ann_end_v29').set_value(23).run()
    app.text_area(key='review_final_dna_editor').set_value('CCCATGAAAGCTTAA').run()
    assert not app.exception
    assert app.number_input(key='review_ann_end_v29').value<=15


def test_only_goi_name_is_editable_and_rename_preserves_coordinates():
    import json
    app=AppTest.from_string(APP,default_timeout=30).run()
    original=app.session_state['review_construct_v29'].sequence
    key=next(k for k in app.session_state.filtered_state if k.startswith('review_final_goi_name_'))
    config=next(json.loads(x.proto.columns) for x in app.dataframe if 'GOI frame' in x.proto.columns)
    assert all(config[c]['disabled'] for c in ('Type','Coordinates (1-based)','Strand','Qualifiers','GOI frame'))
    assert not config.get('Name',{}).get('disabled',False)
    app.session_state[key]={'edited_rows':{0:{'Name':'Renamed_GOI'}},'added_rows':[],'deleted_rows':[]}
    app.run()
    assert not app.exception
    cr=app.session_state['review_construct_v29']
    assert cr.sequence==original and cr.features[0]['label']=='Renamed_GOI'
    assert (cr.features[0]['start'],cr.features[0]['end'])==(3,15)
