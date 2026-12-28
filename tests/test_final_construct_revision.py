from copy import deepcopy
from io import BytesIO, StringIO

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from PIL import Image, ImageChops

from cloneone.legacy.cloning_tools import ConstructResult, gibson_design
from cloneone.legacy.final_review_tools import (
    apply_review_edit,
    apply_review_sequence,
    construct_from_record,
    final_sequence_exports,
    goi_validation,
    payload_document_from_record,
    prepare_review_construct,
    six_frame_translations,
)
from cloneone.legacy.restriction_tools import recognition_hits
from cloneone.legacy.sequence_utils import parse_sequence_upload
from cloneone.legacy.visualization import (
    final_map_artifacts,
    sequence_window_html,
    translation_review_html,
)
from cloneone.services.construct_validation import finalize_construct
from cloneone.services.feature_coordinates import extract_feature


def example():
    return prepare_review_construct(ConstructResult(True,'ligated','CCCATGAAAGCTTAAGGGAATTCCC','ATGAAAGCTTAA',3,15,[],[
        {'type':'CDS','label':'test_goi','start':3,'end':15,'strand':1,
         'qualifiers':{'gene':['test_goi'],'product':['test protein'],'translation':['MKA'],'transl_table':['11']}},
        {'type':'promoter','label':'downstream','start':18,'end':23,'strand':-1,'qualifiers':{'note':['retain me']}}
    ],{'goi_name':'test_goi','topology':'circular'}))


def test_shift_before_goi_changes_global_frame_but_preserves_coding_sequence():
    cr=example();edited=apply_review_edit(cr,1,1,'T')
    f=edited.features[0]
    assert (f['start'],f['end'],f['strand'])==(4,16,1)
    check=goi_validation(edited,f,'+1')
    assert check['frame']=='+2' and check['status']=='PASS'
    assert check['protein']=='MKA*' and not check['selected_frame_matches']
    assert f['qualifiers']['translation']==['MKA']
    assert cr.sequence=='CCCATGAAAGCTTAAGGGAATTCCC'


def test_inside_goi_indel_recalculates_frame_length_and_restores_on_correction():
    cr=example();edited=apply_review_edit(cr,9,9,'A')
    f=edited.features[0]
    assert (f['start'],f['end'])==(3,16)
    assert f['review_status']=='sequence_changed'
    assert 'translation' not in f['qualifiers']
    assert f['qualifiers']['source_translation']==['MKA']
    assert goi_validation(edited,f)['in_frame_length'] is False
    assert goi_validation(edited,f)['status']=='FAIL'
    fixed=apply_review_edit(edited,9,10,'')
    assert fixed.sequence==cr.sequence
    assert goi_validation(fixed,fixed.features[0])['status']=='PASS'
    assert goi_validation(fixed,fixed.features[0])['translation_check']=='PASS'
    assert fixed.features[1]['qualifiers']==cr.features[1]['qualifiers']


def test_whole_editor_multiple_substitutions_preserve_unaffected_annotation():
    cr=example();new=cr.sequence[:6]+'G'+cr.sequence[7:10]+'A'+cr.sequence[11:]
    updated=apply_review_sequence(cr,new)
    assert updated.sequence==new
    assert updated.features[1]==cr.features[1] or updated.features[1]['qualifiers']==cr.features[1]['qualifiers']
    assert updated.features[0]['end']==15
    assert goi_validation(updated,updated.features[0])['translation_check'].startswith('FAIL')


def test_destroyed_or_ambiguous_boundaries_are_quarantined_without_stale_coordinates():
    cr=example();updated=apply_review_edit(cr,0,5,'')
    lost=updated.metadata['review_unmapped_features'][0]
    assert lost['label']=='test_goi' and 'start' not in lost and 'parts' not in lost
    assert all(f['label']!='test_goi' for f in updated.features)
    repeat=prepare_review_construct(ConstructResult(True,'ok','CAAAAGGG',features=[{'type':'gene','label':'ambiguous','start':3,'end':8,'strand':1}]))
    changed=apply_review_sequence(repeat,'CAAAAAGGG')
    assert changed.metadata['review_unmapped_features'][0]['label']=='ambiguous'
    assert 'repeated DNA' in changed.metadata['review_unmapped_features'][0]['review_note']


def test_full_cds_deletion_does_not_silently_disappear():
    cr=example();updated=apply_review_edit(cr,3,15,'')
    assert updated.left_junction is None and updated.right_junction is None
    assert len(updated.metadata['review_unmapped_features'])==1
    assert updated.features[0]['label']=='downstream'


@pytest.mark.parametrize('frame,expected',[('+1','MKA*'),('+2','*KL'),('+3','ESL'),('-1','LSFH'),('-2','*AF'),('-3','KLS')])
def test_all_six_frames_have_hand_derived_translation(frame,expected):
    assert six_frame_translations('ATGAAAGCTTAA')[frame]==expected


def test_internal_stop_and_reverse_cds_qualifiers():
    cr=example();cr.sequence=cr.sequence[:6]+'TAA'+cr.sequence[9:]
    result=goi_validation(cr,cr.features[0])
    assert result['internal_stops_1b']==[2] and result['status']=='FAIL'
    coding='AATGAAAGCTTAA'
    reverse=construct_from_record({'sequence':'CCC'+str(Seq(coding).reverse_complement())+'GG','features':[
        {'type':'CDS','label':'reverse','start':3,'end':16,'strand':-1,'qualifiers':{'codon_start':['2'],'transl_table':['11']}}]})
    result=goi_validation(reverse,reverse.features[0],'-1')
    assert result['protein']=='MKA*' and result['codon_start']==2
    assert result['frame']=='-1' and result['start_1b']==15 and result['end_1b']==4
    assert result['status']=='UNVERIFIED'  # partial codon_start evidence


def test_restriction_highlight_is_recognition_not_cut_and_does_not_change_dna():
    cr=example();before=deepcopy(cr)
    hit=recognition_hits(cr.sequence,'EcoRI',True)[0]
    assert hit['sequence']=='GAATTC' and hit['start']==17
    assert hit['cuts'][0]['top']==18 and hit['cuts'][0]['bottom']==22
    html=sequence_window_html(cr.sequence,0,len(cr.sequence),[{'position':18,'end':23,'kind':'restriction','label':'EcoRI'}])
    assert html.count('<mark ')==6 and 'EcoRI' in html
    assert cr==before


def genbank_record():
    seq='CCCC'+str(Seq('ATGAAAGCTTAA').reverse_complement())+'GGGG'
    rec=SeqRecord(Seq(seq),id='TEST.2',name='TEST',description='source with reverse CDS')
    rec.annotations={'molecule_type':'DNA','organism':'synthetic construct','topology':'linear'}
    rec.features=[SeqFeature(FeatureLocation(4,16,strand=-1),type='CDS',qualifiers={
        'gene':['geneA'],'product':['annotated protein'],'protein_id':['TEST_PROTEIN.1'],
        'translation':['MKA'],'codon_start':['1'],'transl_table':['11'],'note':['original evidence']})]
    data=StringIO();SeqIO.write(rec,data,'genbank')
    upload=BytesIO(data.getvalue().encode());upload.name='gene.gb'
    return parse_sequence_upload(upload)[0]


def test_selected_genbank_cds_metadata_is_projected_into_actual_gibson_insert():
    source=genbank_record();source['selected_feature']=source['features'][0]
    source['selected_sequence']='ATGAAAGCTTAA'
    payload=payload_document_from_record(source,'geneA')
    assert payload.features[0]['strand']==1
    assert payload.features[0]['start']==0 and payload.features[0]['end']==12
    result=gibson_design('GCGCATCGATCGTACGTACG',payload.sequence,8,overlap=5,circular=False)[0]
    cr=prepare_review_construct(finalize_construct(result,payload,circular=False))
    goi=next(f for f in cr.features if f.get('cloneone_goi'))
    assert (goi['start'],goi['end'],goi['strand'])==(8,20,1)
    assert goi['qualifiers']['product']==['annotated protein']
    assert goi['qualifiers']['protein_id']==['TEST_PROTEIN.1']
    assert extract_feature(cr.sequence,goi)[0]=='ATGAAAGCTTAA'
    assert source['features'][0]['start']==4 and source['features'][0]['strand']==-1


def test_source_sequence_mismatch_does_not_copy_genbank_coordinates():
    record=genbank_record();payload=payload_document_from_record(record,'test','ATGAAAGCTTAA')
    assert payload.features==[] and payload.annotations['cloning_metadata_warnings']


def test_exports_use_latest_sequence_qualifiers_and_coordinates_and_reject_stale():
    cr=example();updated=apply_review_edit(cr,1,1,'T')
    with pytest.raises(ValueError,match='Update Translation'):
        final_sequence_exports(updated,'named construct','circular',translation_sequence=cr.sequence)
    output=final_sequence_exports(updated,'named construct','circular',translation_sequence=updated.sequence)
    assert output['fasta'].startswith('>named_construct\n')
    fa=SeqIO.read(StringIO(output['fasta']),'fasta');gb=SeqIO.read(StringIO(output['genbank']),'genbank')
    assert str(fa.seq)==str(gb.seq)==updated.sequence
    cds=next(f for f in gb.features if f.type=='CDS')
    assert (int(cds.location.start),int(cds.location.end),cds.location.strand)==(4,16,1)
    assert cds.qualifiers['product']==['test protein'] and gb.annotations['topology']=='circular'


def test_unmapped_annotations_require_acknowledgement_and_are_documented_not_exported_as_features():
    cr=apply_review_edit(example(),3,15,'')
    with pytest.raises(ValueError,match='Review the changed'):
        final_sequence_exports(cr,'test','linear',translation_sequence=cr.sequence)
    output=final_sequence_exports(cr,'test','linear',translation_sequence=cr.sequence,acknowledge_review=True)
    gb=SeqIO.read(StringIO(output['genbank']),'genbank')
    assert all(f.type!='CDS' for f in gb.features)
    assert 'Unmapped annotations excluded' in gb.annotations['comment'] and 'test_goi' in gb.annotations['comment']


@pytest.mark.parametrize('topology',['circular','linear'])
def test_displayed_map_is_pixel_identical_to_exported_tiff(topology):
    cr=example();features=deepcopy(cr.features)
    features[0]['label']='GOI & long feature label with function and source'
    art=final_map_artifacts(len(cr.sequence),features,'Named construct with a longer descriptive title',topology=topology,dpi=300,
        restriction_sites=[{'enzyme':'EcoRI','position_0b':18,'label':'EcoRI (18)'}])
    with Image.open(BytesIO(art['tiff'])) as tiff,Image.open(BytesIO(art['preview_png'])) as preview:
        assert tiff.format=='TIFF' and round(tiff.info['dpi'][0])==300
        assert tiff.size==preview.size
        assert ImageChops.difference(tiff.convert('RGB'),preview.convert('RGB')).getbbox() is None
        assert tiff.width>=2200 and tiff.height>=900


def test_translation_highlights_known_feature_and_escapes_labels():
    cr=example();cr.features[0]['label']='<script>alert(1)</script>'
    html=translation_review_html(six_frame_translations(cr.sequence)['+1'],len(cr.sequence),'+1',cr.features,cr.features[0]['review_id'])
    assert '#BEDBFF' in html and '&lt;script&gt;' in html and '<script>' not in html


def test_export_recalculates_changed_cds_and_preserves_source_protein():
    cr=apply_review_edit(example(),6,9,'GAA')
    result=final_sequence_exports(cr,'edited','linear',translation_sequence=cr.sequence,acknowledge_review=True)
    gb=SeqIO.read(StringIO(result['genbank']),'genbank')
    cds=next(f for f in gb.features if f.type=='CDS')
    assert cds.qualifiers['translation']==['MEA']
    assert cds.qualifiers['source_translation']==['MKA']
    assert 'protein_id' not in cds.qualifiers


def test_record_wide_source_stays_full_length_after_end_deletion():
    cr=example()
    cr.features.append({'type':'source','start':0,'end':len(cr.sequence),'strand':1,
                        'qualifiers':{'organism':['synthetic construct']}})
    edited=apply_review_edit(cr,0,2,'')
    source=next(f for f in edited.features if f['type']=='source')
    assert (source['start'],source['end'])==(0,len(edited.sequence))
    assert source['qualifiers']['organism']==['synthetic construct']


def test_translation_exception_moves_but_editing_its_codon_invalidates_it():
    cr=prepare_review_construct(ConstructResult(True,'ok','CCATGTGATAAGG',features=[
        {'type':'CDS','label':'recoding','start':2,'end':11,'strand':1,
         'qualifiers':{'transl_except':['(pos:6..8,aa:Sec)'],'translation':['MU']}}
    ]))
    shifted=apply_review_edit(cr,1,1,'A')
    assert shifted.features[0]['qualifiers']['transl_except']==['(pos:7..9,aa:Sec)']
    assert goi_validation(shifted,shifted.features[0])['protein']=='MU*'
    changed=apply_review_edit(cr,5,6,'C')
    assert 'transl_except' not in changed.features[0]['qualifiers']
    assert goi_validation(changed,changed.features[0])['status']=='UNVERIFIED'


def test_reverse_selected_partial_cds_keeps_fuzzy_boundaries_and_export():
    source={'sequence':'GGTTAGCTTTCATCCC','selected_sequence':'ATGAAAGCTTAA',
            'features':[{'type':'CDS','label':'partial','start':2,'end':14,'strand':-1,
                         'parts':[{'start':2,'end':14,'strand':-1,'end_fuzzy':'AfterPosition'}],
                         'qualifiers':{}}]}
    # Source slice is reverse-complemented, with an uncertain 5-prime boundary.
    source['sequence']='GG'+str(Seq(source['selected_sequence']).reverse_complement())+'CCC'
    source['selected_feature']=source['features'][0]
    payload=payload_document_from_record(source,'partial')
    assert payload.features[0]['parts'][0]['start_fuzzy']=='BeforePosition'
    cr=construct_from_record({'sequence':payload.sequence,'features':payload.features})
    result=goi_validation(cr,cr.features[0])
    assert result['partial'] and result['status']=='UNVERIFIED'
    output=final_sequence_exports(cr,'partial','linear',translation_sequence=cr.sequence)
    gb=SeqIO.read(StringIO(output['genbank']),'genbank')
    assert type(gb.features[0].location.start).__name__=='BeforePosition'


def test_long_circular_label_is_external_even_when_its_text_fits_arc_length():
    from cloneone.legacy.visualization import _plasmid_layout
    features=[{'type':'CDS','label':'GOI — named protein coding region','start':420,'end':1800,'strand':1}]
    layout=_plasmid_layout(6000,features,width=760,height=620)
    assert not layout['features'][0]['inline']
    assert any('GOI — named protein coding region' in item['label'] for item in layout['external'])


def test_edit_before_loading_uploaded_record_also_remaps_source_features():
    record=genbank_record()
    result=construct_from_record(record,'A'+record['sequence'])
    assert (result.features[0]['start'],result.features[0]['end'])==(5,17)
    assert result.features[0]['qualifiers']==record['features'][0]['qualifiers']
    assert result.sequence=='A'+record['sequence']


def test_actual_cloning_metadata_callback_carries_custom_name_and_genbank_source():
    import ast
    from pathlib import Path
    from types import SimpleNamespace
    # Execute the actual callback without importing the workbench's page body.
    path=Path(__file__).resolve().parents[1]/'cloneone/ui/workbench.py'
    node=next(n for n in ast.parse(path.read_text(encoding="utf-8")).body if isinstance(n,ast.FunctionDef) and n.name=='_attach_source_metadata_to_construct')
    source=genbank_record();source['selected_feature']=source['features'][0]
    source['selected_sequence']='ATGAAAGCTTAA'
    state={'insert_name_v293':'Custom_GOI','insert_source_record_v293':source,
           'insert_sequence_input':'ATGAAAGCTTAA','cloning_circular':False}
    import copy
    namespace={'st':SimpleNamespace(session_state=state),'copy':copy,
               'payload_document_from_record':payload_document_from_record,'finalize_construct':finalize_construct}
    exec(compile(ast.Module(body=[node],type_ignores=[]),str(path),'exec'),namespace)
    result=gibson_design('GCGCATCGATCGTACGTACG','ATGAAAGCTTAA',8,overlap=5,circular=False)[0]
    reviewed=prepare_review_construct(namespace[node.name](result))
    goi=next(f for f in reviewed.features if f.get('cloneone_goi'))
    assert goi['label']=='Custom_GOI' and goi['qualifiers']['gene']==['geneA']
    assert (goi['start'],goi['end'],goi['strand'])==(8,20,1)
    assert reviewed.metadata['goi_source_metadata']['record_id']=='TEST.2'
    assert source['features'][0]['label']=='geneA'
