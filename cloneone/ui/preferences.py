"""Session-only display preferences and responsive, theme-aware common styles."""
import streamlit as st


def render_preferences():
    with st.sidebar:
        st.selectbox('Language / Sprache / 语言',('en','de','zh'),key='cloneone_language',
            format_func=lambda code:{'en':'English','de':'Deutsch','zh':'简体中文'}[code])
        st.radio('Theme / Design / 主题',('system','light','dark'),key='cloneone_theme',horizontal=True,
            format_func=lambda code:{'system':'Auto','light':'Light / Hell / 白','dark':'Dark / Dunkel / 黑'}[code])


def render_common_style():
    chosen=st.session_state.get('cloneone_theme','system')
    native=getattr(getattr(st.context,'theme',None),'type','light')
    dark=chosen=='dark' or (chosen=='system' and native=='dark')
    palette=('--co-bg:#0d1117;--co-surface:#161b22;--co-fg:#f2f5fa;--co-muted:#b7c5d6;--co-accent:#8dccff;--co-active:#1267ac;--co-border:#728ba5;'
        if dark else '--co-bg:#ffffff;--co-surface:#f5f7fa;--co-fg:#16324f;--co-muted:#355c7d;--co-accent:#0065bd;--co-active:#0065bd;--co-border:#7692ac;')
    logo_rule='img[alt="CloneOne logo"]{background:#fff !important;border-radius:8px;padding:8px;}' if dark else ''
    st.markdown('<style>'+logo_rule+':root{'+palette+'''}
      [data-testid="stAppViewContainer"], [data-testid="stApp"] {background:var(--co-bg);color:var(--co-fg);}
      [data-testid="stHeader"] {background:var(--co-bg);}
      [data-testid="stSidebar"] {background:var(--co-surface);color:var(--co-fg);}
      [data-testid="stHeader"] button,[data-testid="stSidebar"] button {color:var(--co-fg) !important;}
      [data-testid="stExpandSidebarButton"] span {color:var(--co-fg) !important;}
      [data-testid="stMainBlockContainer"] {padding-top:4rem !important;}
      [data-testid="stMarkdownContainer"] h1,[data-testid="stMarkdownContainer"] h2,
      [data-testid="stMarkdownContainer"] h3,[data-testid="stMarkdownContainer"] h4 {color:var(--co-fg) !important;}
      [data-testid="stWidgetLabel"],label,[data-testid="stCaptionContainer"] {color:var(--co-fg) !important;}
      .cloneone-section-kicker {color:var(--co-accent) !important;}
      [data-testid="stButton"] button, [data-testid="stDownloadButton"] button,
      [class*="st-key-home_card_"] button {color:var(--co-accent) !important;border-color:var(--co-border) !important;background:var(--co-bg) !important;min-height:44px;touch-action:manipulation;}
      button[kind="primary"], [data-testid="stButton"] button[kind="primary"],
      [class*="st-key-showcase_top_"] button[kind="primary"] {background:var(--co-active) !important;color:#fff !important;border-color:var(--co-active) !important;}
      button:focus-visible, input:focus-visible, textarea:focus-visible {outline:3px solid var(--co-accent) !important;outline-offset:2px;}
      [data-baseweb="tab-list"] {gap:.35rem;flex-wrap:wrap;overflow:visible;}
      [data-baseweb="tab"] {color:var(--co-fg);min-height:44px;}
      [data-baseweb="tab"][aria-selected="true"] {background:var(--co-active);color:#fff;border-radius:6px;}
      [data-testid="stButtonGroup"] button {color:var(--co-accent) !important;background:var(--co-surface) !important;border-color:var(--co-border) !important;min-height:44px;}
      [data-testid="stButtonGroup"] button[data-selected], [data-testid="stButtonGroup"] button[aria-checked="true"], [data-testid="stButtonGroup"] button[aria-pressed="true"] {color:#fff !important;background:var(--co-active) !important;}
      input,textarea,[data-baseweb="select"]>div {color:var(--co-fg) !important;background:var(--co-surface) !important;}
      [data-baseweb="popover"] [role="listbox"], [role="option"] {background:var(--co-surface) !important;color:var(--co-fg) !important;}
      [role="option"][aria-selected="true"] {background:var(--co-active) !important;color:#fff !important;}
      a {color:var(--co-accent);}
      mark {color:#17202a !important;background:#ffe47a;}
      [data-testid="stColumn"] {min-width:0;}
      img {max-width:100%;object-fit:contain;}
      @media(max-width:780px){[data-testid="stMainBlockContainer"]{padding-left:1rem;padding-right:1rem;padding-top:4rem !important;}
        [data-testid="stHorizontalBlock"]{flex-wrap:wrap;gap:.55rem;}
        [data-testid="stColumn"]{flex:1 1 260px;min-width:0;width:100%;}
        .st-key-cloneone_main_navigation [data-testid="stColumn"]{flex:1 1 calc(50% - .55rem);width:auto;}
        [class*="st-key-showcase_top_"] button{min-height:46px;}
        [data-testid="stMetricValue"]{font-size:1.25rem;white-space:normal;}
        [data-testid="stMarkdownContainer"] h1{font-size:1.85rem;}}
    </style>''',unsafe_allow_html=True)
