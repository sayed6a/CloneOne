"""Navigation state shared by the showcase and scientific workspaces."""
import streamlit as st

PREFERENCE_KEYS=frozenset({'cloneone_language','cloneone_theme'})
TOP_KEY='showcase_top_nav_v2137'


def request_top():
    st.session_state['scroll_top_requested_v2101']=True


def change_view(key, value):
    if key == TOP_KEY:
        # Every main-tab visit starts at its entry page; preferences are separate.
        for child in ('showcase_home_page_v2160','showcase_resources_page_v2162',
                      'showcase_course_v2150','showcase_guide_return','showcase_support_section_v2137',
                      'showcase_legal_section_v2140','showcase_home_guide'):
            st.session_state.pop(child,None)
        st.session_state['showcase_home_page_v2160']='overview'
        st.session_state['showcase_resources_page_v2162']='overview'
    st.session_state[key]=value
    request_top()


def render_scroll_reset(route=None):
    from streamlit.components.v1 import html
    signature=tuple(str(st.session_state.get(k,'')) for k in (
        'cloneone_surface_v2137',TOP_KEY,'showcase_home_page_v2160','showcase_resources_page_v2162',
        'showcase_course_v2150','showcase_home_guide','cloneone_tools_workspace_v2150','basic_tools_domain_v2190',
        'basic_tools_active_v2137','workflow_tabs'))+(str(route or ''),)
    changed=signature!=st.session_state.get('cloneone_visible_route')
    st.session_state['cloneone_visible_route']=signature
    should_reset=st.session_state.pop('scroll_top_requested_v2101',False) or changed
    script='''<script>
      (()=>{try{
        const w=window.parent,d=w.document;
        const scrollTop=()=>{
          for(const el of [d.scrollingElement,d.querySelector('[data-testid="stMain"]'),
            d.querySelector('[data-testid="stAppViewContainer"]'),d.querySelector('section.main')])
            if(el){el.scrollTop=0;el.scrollTo({top:0,left:0,behavior:'auto'});}
          w.scrollTo(0,0);
        };
        const reset=()=>{scrollTop();[25,80,180,320].forEach(delay=>w.setTimeout(scrollTop, delay));
          w.requestAnimationFrame(scrollTop);};
        // Native tabs can switch without a Python rerun. Bind once per document.
        if(w.cloneoneTabScrollHandler) d.removeEventListener('click',w.cloneoneTabScrollHandler,true);
        w.cloneoneTabScrollHandler=e=>{if(e.target.closest('[role="tab"]') && !e.target.closest('.st-key-rna_workflow,.st-key-rna_final_review')) reset();};
        d.addEventListener('click',w.cloneoneTabScrollHandler,true);
        d.documentElement.dataset.cloneoneMainScrollTop='cloneoneMainScrollTopV2132';
        if(RESET_NOW) reset();
      }catch(_){}})();
    </script>'''
    html(script.replace('RESET_NOW','true' if should_reset else 'false'),height=0)
