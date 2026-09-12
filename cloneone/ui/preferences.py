"""One global language control and styles that inherit the surrounding appearance."""
import streamlit as st


def render_language_selector():
    """Render once in the shared shell, outside forms, fragments and tool pages.

    Streamlit stores this keyed widget's value before rerunning the entire app.
    Page renderers therefore use the new language from their first instruction.
    No navigation/reset callback or hard reload is needed (or safe for user work).
    """
    st.session_state.pop('cloneone_theme', None)  # Migrate an existing session.
    if st.session_state.get('cloneone_language', 'en') not in {'en', 'de', 'zh'}:
        st.session_state['cloneone_language'] = 'en'
    with st.container(
        key='cloneone_global_header', horizontal=True,
        horizontal_alignment='right', vertical_alignment='center', gap='small',
    ):
        st.selectbox(
            'Language / Sprache / 语言', ('en', 'de', 'zh'), key='cloneone_language',
            format_func=lambda code: {'en': 'English', 'de': 'Deutsch', 'zh': '简体中文'}[code],
            label_visibility='collapsed', width=156,
        )


def render_common_style():
    # Streamlit 1.62 sets color-scheme on the app and sidebar, including native
    # theme changes. Resolve colors in CSS, not from lagging st.context.theme.
    # System colors also provide a readable fallback before light-dark support.
    st.markdown('''<style id="cloneone-common-style">
      :root {color-scheme:light dark;
        --co-bg:Canvas;--co-surface:Canvas;--co-fg:CanvasText;--co-muted:CanvasText;
        --co-accent:LinkText;--co-active:#0065bd;--co-border:GrayText;--co-logo-bg:#fff;}
      @supports (color:light-dark(#fff,#000)) {
        :root {--co-bg:light-dark(#ffffff,#0d1117);--co-surface:light-dark(#f5f7fa,#161b22);
          --co-fg:light-dark(#16324f,#f2f5fa);--co-muted:light-dark(#355c7d,#b7c5d6);
          --co-accent:light-dark(#0065bd,#8dccff);--co-active:light-dark(#0065bd,#1267ac);
          --co-border:light-dark(#7692ac,#728ba5);--co-logo-bg:light-dark(transparent,#fff);}
      }
      /* Leave native app backgrounds, inputs, alerts, tables and popovers to Streamlit. */
      /* The framework menu also exposes Light/Dark/System. Suppress its launcher
         and popover so it cannot provide a second appearance selector. Native
         theme inheritance remains active; CloneOne has its own navigation. */
      [data-testid="stMainMenu"], [data-testid="stMainMenuPopover"] {display:none !important;}
      img[alt="CloneOne logo"] {background:var(--co-logo-bg) !important;border-radius:8px;box-sizing:border-box;}
      [data-testid="stApp"] [data-testid="stMainBlockContainer"] {padding-top:4rem !important;}
      .st-key-cloneone_global_header {position:relative;max-width:100%;margin-bottom:0;}
      .st-key-cloneone_global_header [data-testid="stSelectbox"] {max-width:100%;margin-inline-start:auto;}
      .st-key-cloneone_global_header [data-baseweb="select"]>div {min-height:44px;}
      [data-testid="stMarkdownContainer"] h1,[data-testid="stMarkdownContainer"] h2,
      [data-testid="stMarkdownContainer"] h3,[data-testid="stMarkdownContainer"] h4 {color:var(--co-fg) !important;}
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
      [data-testid="stMarkdownContainer"] a {color:var(--co-accent);}
      mark {color:#17202a !important;background:#ffe47a;}
      [data-testid="stColumn"] {min-width:0;}
      img {max-width:100%;object-fit:contain;}
      @media(max-width:780px){[data-testid="stMainBlockContainer"]{padding-left:1rem;padding-right:1rem;}
        [data-testid="stHorizontalBlock"]{flex-wrap:wrap;gap:.55rem;}
        [data-testid="stColumn"]{flex:1 1 260px;min-width:0;width:100%;}
        .st-key-cloneone_main_navigation [data-testid="stColumn"]{flex:1 1 calc(50% - .55rem);width:auto;}
        [class*="st-key-showcase_top_"] button{min-height:46px;}
        [data-testid="stMetricValue"]{font-size:1.25rem;white-space:normal;}
        [data-testid="stMarkdownContainer"] h1{font-size:1.85rem;}}
    </style>''',unsafe_allow_html=True)
