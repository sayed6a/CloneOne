"""Shared-shell reruns and appearance contracts; AppTest is not a browser renderer."""
import re
from copy import deepcopy
from pathlib import Path
from types import SimpleNamespace

import pytest
from streamlit.testing.v1 import AppTest
from streamlit.util import calc_hash

from cloneone.core.contracts import MoleculeType
from cloneone.public_tools import public_tools
from cloneone.services.analysis_identity import fingerprint
from cloneone.services.sequence_io import document_from_sequence, parse_uploaded_sequences
from cloneone.ui.sequence_input import INPUT_DOCS_KEY

ROOT = Path(__file__).resolve().parents[1]
APP = ROOT / 'cloneone/ui/application.py'


def _workspace(tool, workspace='cloning'):
    app = AppTest.from_file(APP, default_timeout=30)
    app.session_state['cloneone_surface_v2137'] = 'tools'
    app.session_state['cloneone_tools_workspace_v2150'] = workspace
    app.session_state['workflow_tabs'] = tool
    app.session_state['basic_tools_active_v2137'] = tool
    return app


def _header(app):
    assert not app.exception
    controls = [x for x in app.selectbox if x.key == 'cloneone_language']
    assert len(controls) == 1
    assert not any(x.key == 'cloneone_language' for x in app.sidebar.selectbox)
    assert app.main.selectbox(key='cloneone_language').value in {'en', 'de', 'zh'}
    assert controls[0].options == ['English', 'Deutsch', '简体中文']
    assert controls[0].proto.label_visibility.value == 2  # Collapsed, accessible label retained.
    blocks = [b for b in app.main.get('flex_container')
              if b.proto.id.endswith('-cloneone_global_header')]
    assert len(blocks) == 1
    flex = blocks[0].proto.flex_container
    assert flex.direction == flex.HORIZONTAL and flex.justify == flex.JUSTIFY_END
    assert flex.wrap and blocks[0].proto.width_config.use_stretch
    # The language bar precedes the page header/content, with no floating overlap.
    assert next(b for b in app.main.children.values() if b.type != 'markdown') is blocks[0]
    assert len(blocks[0].selectbox) == 1 and not blocks[0].button
    for kind in ('selectbox', 'radio', 'checkbox', 'button', 'button_group'):
        for widget in app.get(kind):
            assert 'theme' not in str(widget.key).lower()
            assert str(widget.label).lower() not in {
                'theme', 'appearance', 'day mode', 'night mode', 'theme / design / 主题',
            }
    assert 'cloneone_theme' not in app.session_state


@pytest.mark.parametrize('legacy_theme', [None, 'dark'])
def test_global_header_removes_theme_and_migrates_existing_session(legacy_theme):
    app = AppTest.from_file(APP, default_timeout=30)
    if legacy_theme:
        app.session_state['cloneone_theme'] = legacy_theme
    app.run()
    _header(app)
    assert app.main.selectbox(key='cloneone_language').value == 'en'


@pytest.mark.parametrize('surface', [
    'Workspace', 'Home', 'Tools', 'Resources', 'Support', 'Basic Tools',
    'GOI Optimization Tool', 'RNA Expression Cloning',
    'RNA Final Construct Validation', 'Final Construct Validation', 'Sequenced Construct Validation',
])
def test_header_is_global_on_every_navigation_surface(surface):
    if surface in {'Workspace', 'Home', 'Tools', 'Resources', 'Support'}:
        app = AppTest.from_file(APP, default_timeout=30)
        app.session_state['showcase_top_nav_v2137'] = surface
    else:
        app = _workspace('Translate', 'basic') if surface == 'Basic Tools' else _workspace(surface)
    app.run()
    _header(app)


@pytest.mark.parametrize('slug', [tool.slug for tool in public_tools()])
def test_direct_routes_share_the_header_and_keep_route_on_language_change(slug):
    app = AppTest.from_file(APP, default_timeout=30)
    # AppTest.switch_page only accepts files. Callable Streamlit Pages in 1.62
    # use the URL-path hash; this exercises the real application's route registry.
    app._page_hash = calc_hash(slug)
    app.run()
    _header(app)
    assert app.session_state['cloneone_visible_route'][-1] == slug
    app.selectbox(key='cloneone_language').set_value('de').run()
    _header(app)
    assert app.session_state['cloneone_language'] == 'de'
    assert app.session_state['cloneone_visible_route'][-1] == slug


def test_language_event_reruns_whole_script_once_with_current_catalogue_and_stable_widgets():
    app = AppTest.from_string('''
from cloneone.ui.i18n import st
from cloneone.ui.preferences import render_language_selector, render_common_style
st.session_state['render_count'] = st.session_state.get('render_count', 0) + 1
render_common_style()
render_language_selector()
st.title('Tools')
st.text_area('DNA sequence', key='draft')
st.selectbox('Expression host', ('E. coli K-12', 'CHO'), key='host')
st.multiselect('Restriction enzymes', ('EcoRI', 'BamHI'), key='enzymes')
''', default_timeout=30).run()
    app.text_area(key='draft').set_value('>my_gene\nATGAAATAA').run()
    app.selectbox(key='host').set_value('CHO').run()
    app.multiselect(key='enzymes').set_value(['BamHI']).run()
    ids = {x.key: x.proto.id for kind in ('text_area', 'selectbox', 'multiselect') for x in app.get(kind)}
    for language, heading in [('de', 'Werkzeuge'), ('zh', '工具'), ('en', 'Tools')]:
        count = app.session_state['render_count']
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert app.session_state['render_count'] == count + 1
        assert app.title[0].value == heading
        assert app.text_area(key='draft').value == '>my_gene\nATGAAATAA'
        assert app.selectbox(key='host').value == 'CHO'
        assert app.multiselect(key='enzymes').value == ['BamHI']
        assert ids == {x.key: x.proto.id for kind in ('text_area', 'selectbox', 'multiselect') for x in app.get(kind)}
        assert not app.query_params


def test_language_rerun_preserves_loaded_dna_translation_result_frame_and_draft():
    app = _workspace('Translate', 'basic').run()
    text = '>my_gene [organism=synthetic construct]\nATGAAAGCTTAAGGG'
    app.text_area(key='translate_v2139_paste_text').set_value(text).run()
    app.button(key='translate_v2139_load_paste').click().run()
    app.button(key='run_translate_v2183').click().run()
    app.selectbox(key='translate_selected_frame_v2183').set_value('-2').run()
    assert not app.exception
    result = fingerprint(app.session_state['translate_result_v2139'])
    document = fingerprint(app.session_state[INPUT_DOCS_KEY])
    for language in ('de', 'zh', 'en'):
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert app.session_state['basic_tools_active_v2137'] == 'Translate'
        assert app.text_area(key='translate_v2139_paste_text').value == text
        assert app.selectbox(key='translate_selected_frame_v2183').value == '-2'
        assert fingerprint(app.session_state['translate_result_v2139']) == result
        assert fingerprint(app.session_state[INPUT_DOCS_KEY]) == document
        assert len(app.get('download_button')) == 3


def test_language_rerun_preserves_goi_inputs_and_host():
    app = _workspace('GOI Optimization Tool')
    app.session_state['expr_cds'] = '>candidate\nATG' + 'GCT' * 12 + 'TAA'
    app.run()
    app.selectbox(key='expr_host_v22').set_value('E. coli K-12').run()
    app.selectbox(key='cloneone_language').set_value('de').run()
    assert app.session_state['cloneone_surface_v2137'] == 'tools'
    app.button(key='run_expression_v210').click().run()
    assert not app.exception
    stable_keys = ['expr_cds', 'expr_host_v22', 'donor_group']
    before = {k: fingerprint(app.session_state[k]) for k in stable_keys}
    for language in ('de', 'zh', 'en'):
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert app.session_state['workflow_tabs'] == 'GOI Optimization Tool'
        assert before == {k: fingerprint(app.session_state[k]) for k in stable_keys}
    app.text_area(key='expr_cds').set_value('>candidate\nATG' + 'GCA' * 12 + 'TAA').run()
    assert not app.exception
    assert 'expr_opt_v22' not in app.session_state
    assert 'expr_design_v22' not in app.session_state



def test_language_rerun_preserves_rna_cassette_context_and_stage():
    app = _workspace('RNA Expression Cloning')
    app.session_state[INPUT_DOCS_KEY] = [document_from_sequence(
        'ATCGTTACGATCGGACTTGACTACGATCGATCGTACGATCGATCGTAGCTACGATCGATCGTA', name='RNA_input')]
    app.run()
    app.selectbox(key='rna_expression_source_taxon').set_value('Bacteria').run()
    app.button(key='rna_expression_plan_run_v130').click().run()
    app.button(key='rna_expression_cassette_build_v130').click().run()
    assert not app.exception
    keys = [INPUT_DOCS_KEY, 'rna_expression_source_taxon', 'rna_expression_host_v130',
            'rna_expression_plan_v130', 'rna_expression_cassette_v130']
    before = {k: fingerprint(app.session_state[k]) for k in keys}
    for language in ('de', 'zh', 'en'):
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert app.session_state['workflow_tabs'] == 'RNA Expression Cloning'
        assert before == {k: fingerprint(app.session_state[k]) for k in keys}


def test_language_rerun_preserves_manual_edit_annotations_frame_and_stale_translation():
    from cloneone.legacy.cloning_tools import ConstructResult
    app = _workspace('Final Construct Validation')
    app.session_state['review_construct_v29'] = ConstructResult(
        True, 'ligated', 'CCCATGAAAGCTTAAGGGAATTCCC', 'ATGAAAGCTTAA', 3, 15, [],
        [{'type': 'CDS', 'label': 'GOI', 'start': 3, 'end': 15, 'strand': 1,
          'qualifiers': {'gene': ['GOI']}}], {'goi_name': 'GOI', 'topology': 'circular'})
    app.run()
    app.selectbox(key='review_frame_v29').set_value('-2').run()
    app.text_area(key='review_final_dna_editor').set_value('TCCCATGAAAGCTTAAGGGAATTCCC').run()
    assert not app.exception and app.session_state['review_translation_stale_v29']
    keys = ['review_construct_v29', 'review_final_dna_editor', 'review_frame_v29',
            'review_translation_snapshot_v29', 'review_translation_stale_v29', 'review_history_v29']
    before = {k: fingerprint(app.session_state[k]) for k in keys}
    for language in ('de', 'zh', 'en'):
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert before == {k: fingerprint(app.session_state[k]) for k in keys}
        assert not app.get('download_button')
        assert app.session_state['workflow_tabs'] == 'Final Construct Validation'


@pytest.mark.parametrize('sequence', ['ATGAAAGCTTAA', 'AUGCGUAUGC', 'MKWAQLFVKGH'])
def test_language_rerun_preserves_parsed_upload_bytes_and_metadata(sequence):
    raw = ('>uploaded_gene [organism=synthetic construct]\n' + sequence).encode()
    documents = parse_uploaded_sequences(SimpleNamespace(name='candidate.fasta', getvalue=lambda: raw))
    app = _workspace('Protein Sequence Analysis', 'basic')
    app.session_state[INPUT_DOCS_KEY] = documents
    app.run()
    original = deepcopy(app.session_state[INPUT_DOCS_KEY])
    app.selectbox(key='cloneone_language').set_value('zh').run()
    _header(app)
    assert app.session_state[INPUT_DOCS_KEY] == original
    assert app.session_state[INPUT_DOCS_KEY][0].original_content == raw


def test_language_rerun_preserves_protein_analysis_results():
    app = _workspace('Protein Sequence Analysis', 'basic')
    app.session_state[INPUT_DOCS_KEY] = [document_from_sequence(
        'MKWVTFISLLFLFSSAYSRGVFRRDTHKSEIAHRFKDLGE', name='candidate', molecule_type=MoleculeType.PROTEIN)]
    app.run()
    app.button(key='run_protein_analysis_v2180').click().run()
    assert not app.exception
    keys = [INPUT_DOCS_KEY, 'protein_analysis_result_v2180', 'protein_expression_profile_v1200']
    before = {k: fingerprint(app.session_state[k]) for k in keys}
    for language in ('de', 'zh', 'en'):
        app.selectbox(key='cloneone_language').set_value(language).run()
        _header(app)
        assert before == {k: fingerprint(app.session_state[k]) for k in keys}


@pytest.mark.parametrize('language', ['de', 'zh'])
def test_enzyme_identifiers_remain_exact_and_distinct_in_existing_catalogues(language):
    import json

    from cloneone.legacy.enzyme_data import ENZYMES
    from cloneone.ui.i18n import translate
    names = list(ENZYMES)
    assert [translate(name, language) for name in names] == names
    curated = json.loads((ROOT / 'cloneone/data/ui_curated.json').read_text(encoding="utf-8"))[language]
    assert curated['NheI'] == 'NheI' and curated['NdeI'] == 'NdeI'


def test_legacy_identity_cache_retains_source_but_invalidates_annotation_changes():
    app = AppTest.from_string('''
from cloneone.ui.i18n import st
from cloneone.ui.preferences import render_language_selector
from cloneone.services.sequence_io import parse_single_nucleotide_input
from cloneone.ui.sequence_input import render_legacy_identity_summary
render_language_selector()
sequence, record = parse_single_nucleotide_input('>candidate\\nATGAAATAA')
record['features'] = st.session_state.get('features', [])
st.session_state['observed'] = render_legacy_identity_summary(sequence, record, key_prefix='legacy', name='candidate')
''', default_timeout=30).run()
    before = deepcopy(app.session_state['observed'])
    app.selectbox(key='cloneone_language').set_value('de').run()
    assert not app.exception
    after = deepcopy(app.session_state['observed'])
    before_stable = deepcopy(before)
    after.get('annotations', {}).get('display_identity', {}).pop('source_record_id', None)
    before_stable.get('annotations', {}).get('display_identity', {}).pop('source_record_id', None)
    assert after == before_stable
    feature = {'type': 'CDS', 'start': 0, 'end': 9, 'strand': 1, 'label': 'changed', 'qualifiers': {'note': ['retained']}}
    app.session_state['features'] = [feature]
    app.run()
    assert not app.exception and app.session_state['observed']['features'] == [feature]
    assert app.session_state['observed']['annotations']['display_identity']['source_record_id'] != before['annotations']['display_identity']['source_record_id']


def _contrast(fg, bg):
    def luminance(hex_color):
        channels = [int(hex_color.lstrip('#')[i:i+2], 16) / 255 for i in (0, 2, 4)]
        linear = [c / 12.92 if c <= .04045 else ((c + .055) / 1.055) ** 2.4 for c in channels]
        return sum(c * w for c, w in zip(linear, (.2126, .7152, .0722)))
    values = sorted([luminance(fg), luminance(bg)])
    return (values[1] + .05) / (values[0] + .05)


@pytest.mark.parametrize('mode', [0, 1], ids=['light', 'dark'])
def test_automatic_style_palettes_have_readable_contrast_without_theme_state(mode):
    app = AppTest.from_string('from cloneone.ui.preferences import render_common_style\nrender_common_style()').run()
    assert not app.exception and 'cloneone_theme' not in app.session_state
    css = app.markdown[0].value
    pairs = {name: (light, dark) for name, light, dark in re.findall(
        r'--co-(\w+):light-dark\((#[\da-f]{6}),(#[\da-f]{6})\)', css)}
    colors = {name: values[mode] for name, values in pairs.items()}
    for fg in ('fg', 'muted', 'accent'):
        for bg in ('bg', 'surface'):
            assert _contrast(colors[fg], colors[bg]) >= 4.5, (mode, fg, bg)
    assert _contrast('#ffffff', colors['active']) >= 4.5
    assert 'color-scheme:light dark' in css and '@supports (color:light-dark' in css
    for fallback in ('--co-bg:Canvas;', '--co-fg:CanvasText;', '--co-accent:LinkText;'):
        assert fallback in css
    # Native inputs, tables and alerts inherit Streamlit's theme without overrides.
    assert '[data-testid="stApp"] {background:' not in css
    assert '[role="option"]' not in css
    assert '[data-testid="stMainMenu"], [data-testid="stMainMenuPopover"] {display:none !important;}' in css
    assert '@media(max-width:780px)' in css
    header_css = '\n'.join(line for line in css.splitlines() if '.st-key-cloneone_global_header ' in line)
    assert 'max-width:100%' in header_css and 'margin-inline-start:auto' in header_css
    assert not re.search(r'position:\s*(?:absolute|fixed)|z-index:', header_css)


def test_sequence_view_colors_preserve_highlights_in_both_appearances():
    from cloneone.legacy.expression_visualization import final_construct_html
    from cloneone.legacy.visualization import sequence_window_html, translation_review_html
    dna = sequence_window_html('GAATTCATG', 0, 9, [{'position': 1, 'end': 6, 'kind': 'restriction', 'label': 'EcoRI'}])
    protein = translation_review_html('MK*', 9, '+1', [])
    for markup in (dna, protein):
        assert 'background:#FBFCFE' in markup
        assert '#152739' in markup
    assert 'EcoRI' in dna and '#FFD18C' in dna
    assert 'background:transparent;color:#152739' in protein
    assert 'background:#F4CCCC;color:#152739' in protein
    for bg in ('#FFD18C', '#BEDBFF', '#D9EAD3', '#F4CCCC'):
        assert _contrast('#152739', bg) >= 4.5
    # Pale expression figures remain readable even when their parent uses white text.
    assert 'background:white;color:#16324f;' in final_construct_html('ATGAAA', [], [])
