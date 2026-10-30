"""Styling for CloneOne tool screens shown inside CloneOne for Mac."""

from __future__ import annotations

from cloneone.ui.i18n import st

_DESKTOP_CSS = """
<style id="cloneone-desktop-style">
  /* The Mac window provides navigation, so Streamlit's own chrome is hidden. */
  [data-testid="stSidebar"], [data-testid="stSidebarCollapsedControl"],
  [data-testid="collapsedControl"], [data-testid="stHeader"], [data-testid="stToolbar"],
  [data-testid="stDecoration"], [data-testid="stStatusWidget"] { display: none !important; }
  html, body, .stApp, .stMarkdown, button, input, textarea, select {
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif !important;
  }
  .stApp { background: #FFFFFF; color: #1D1D1F; }
  [data-testid="stMainBlockContainer"] {
    padding: 12px 18px 32px !important; max-width: 100% !important;
  }
  h1 { font-size: 1.3rem !important; } h2 { font-size: 1.12rem !important; }
  h3 { font-size: 1rem !important; }
  .stButton button[kind="primary"]:not(:disabled),
  .stDownloadButton button[kind="primary"]:not(:disabled) {
    background: #145DA0; border-color: #145DA0;
  }
  /* A button that cannot be pressed yet must not look like one that can. */
  .stButton button:disabled, .stDownloadButton button:disabled {
    background: #EEF0F2 !important; border-color: #DADDE1 !important; color: #8D939C !important;
  }
</style>
"""


def render_desktop_style() -> None:
    st.markdown(_DESKTOP_CSS, unsafe_allow_html=True)
