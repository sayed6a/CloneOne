"""Shared visual language for the public Basic Tools surfaces."""

from __future__ import annotations

from cloneone.ui.i18n import st


def render_basic_tools_css() -> None:
    """Apply the same heading, card and action styling to embedded and direct tools."""
    st.markdown(
        """
        <style id="cloneone-basic-tools-v2182">
        [data-testid="stMainBlockContainer"] { padding-top: 1.35rem !important; }
        [data-testid="stVerticalBlockBorderWrapper"] {
            border-radius: 16px !important;
            border-color: rgba(20,93,160,.22) !important;
        }
        [data-testid="stMarkdownContainer"] h3 {
            color: var(--co-fg,#16324F);
            font-size: 1.12rem;
            font-weight: 700;
            letter-spacing: -.01em;
            margin-top: .65rem;
        }
        [data-testid="stMarkdownContainer"] h4 {
            color: var(--co-muted,#355C7D);
            font-size: .98rem;
            font-weight: 650;
            margin-top: .55rem;
        }
        [data-testid="stButton"] button[kind="primary"] {
            background: var(--co-active,#145DA0) !important;
            border-color: var(--co-active,#145DA0) !important;
            border-radius: 10px !important;
            font-weight: 650;
        }
        [data-testid="stDownloadButton"] button {
            border-color: var(--co-border,#145DA0) !important;
            color: var(--co-accent,#145DA0) !important;
            border-radius: 10px !important;
            font-weight: 600;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )
