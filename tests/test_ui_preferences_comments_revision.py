from copy import deepcopy
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from cloneone import support_comments as comments
from cloneone.deployment import clear_all_session_data
from cloneone.ui.showcase import _stable_key

APP=Path(__file__).resolve().parents[1]/'cloneone/ui/application.py'


def test_reset_preserves_display_preferences_but_discards_sequence():
    state={'cloneone_language':'zh','cloneone_theme':'dark','expr_cds':'ATGGAATAG'}
    clear_all_session_data(state,preserve_navigation=False)
    assert state['cloneone_language']=='zh'
    assert 'cloneone_theme' not in state
    assert 'expr_cds' not in state


def test_resources_course_returns_to_its_parent_and_main_tab_visits_reset():
    from cloneone.learning import COURSE_TRACKS
    course=COURSE_TRACKS[0]
    app=AppTest.from_file(APP,default_timeout=30).run()
    app.button(key='showcase_top_resources_v2137').click().run()
    app.button(key='home_course_'+_stable_key(course.course_id)+'_v2150').click().run()
    assert not app.exception
    assert any(x.value=='## '+course.title for x in app.markdown)
    app.button(key='learning_back_v2162').click().run()
    assert any(x.value=='## Learning & Courses' for x in app.markdown)
    app.button(key='home_course_'+_stable_key(course.course_id)+'_v2150').click().run()
    app.button(key='showcase_top_tools_v2137').click().run()
    app.button(key='showcase_top_resources_v2137').click().run()
    assert 'showcase_course_v2150' not in app.session_state
    assert any(x.value=='## Learning & Courses' for x in app.markdown)


@pytest.mark.parametrize('language',['de','zh'])
def test_language_survives_routes_and_canonical_host_values(language):
    app=AppTest.from_file(APP,default_timeout=30).run()
    app.selectbox(key='cloneone_language').set_value(language).run()
    assert not app.exception
    assert app.button(key='showcase_top_tools_v2137').label==('Werkzeuge' if language=='de' else '工具')
    app.button(key='showcase_top_tools_v2137').click().run()
    app.button(key='showcase_top_home_v2137').click().run()
    assert app.session_state['cloneone_language']==language
    isolated=AppTest.from_string('from cloneone.ui.host_selection import recipient_selector\nr=recipient_selector("test_host")',default_timeout=20)
    isolated.session_state['cloneone_language']=language
    isolated.run()
    isolated.radio(key='test_host_system').set_value('eukaryotic').run()
    isolated.selectbox(key='test_host_host').set_value('CHO').run()
    assert isolated.session_state['test_host_host']=='CHO'
    assert isolated.session_state['test_host_system']=='eukaryotic'


def test_git_comments_are_moderated_threaded_and_retry_conflicts(monkeypatch):
    for key,value in {'CLONEONE_COMMENTS_BACKEND':'github','CLONEONE_COMMENTS_ENABLED':'true',
        'CLONEONE_COMMENTS_GITHUB_REPOSITORY':'owner/comments','CLONEONE_COMMENTS_GITHUB_TOKEN':'test-token'}.items():
        monkeypatch.setenv(key,value)
    store=[];state={'sha':0,'conflict':True}
    def read(): return deepcopy(store),{'sha':str(state['sha']),'branch':'comments'}
    def request(method,path,payload):
        import base64
        import json
        assert method=='PUT' and path=='/contents/comments.json'
        if state['conflict']:
            state['conflict']=False; state['sha']+=1
            raise comments._CommentConflict()
        assert payload['sha']==str(state['sha'])
        store[:]=json.loads(base64.b64decode(payload['content']))
        state['sha']+=1
    monkeypatch.setattr(comments,'_git_read',read)
    monkeypatch.setattr(comments,'_git_request',request)
    comments.submit_comment('Researcher','Question about the tool','Institute')
    assert len(store)==1 and store[0]['status']=='pending'
    assert not comments.published_comments()
    parent=store[0]['id']; comments.moderate_comment(parent,status='approved',admin_reply='Team response')
    comments.submit_comment('Another researcher','Follow-up','Other institute',parent_id=parent)
    child=store[1]['id']; comments.moderate_comment(child,status='approved')
    published=comments.published_comments()
    assert len(published)==2 and published[1].parent_id==parent and published[1].institution=='Other institute'
    comments.moderate_comment(parent,status='hidden')
    assert not comments.published_comments()
    with pytest.raises(ValueError,match='no longer published'):
        comments.submit_comment('A','Reply','I',parent_id=parent)
