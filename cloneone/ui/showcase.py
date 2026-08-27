"""Public CloneOne showcase and navigation interface."""

from __future__ import annotations

import os

import streamlit as st

from branding import cloneone_logo_svg
from cloneone import __version__
from cloneone.distribution import configured_downloads
from cloneone.ui.auth_ui import auth_is_configured, is_authenticated, start_login

TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")


def _set_state(key: str, value: str) -> None:
    st.session_state[key] = value


def _open_surface(surface: str) -> None:
    st.session_state["cloneone_surface_v2137"] = surface


def _showcase_css() -> None:
    st.markdown(
        """
        <style id="cloneone-showcase-v2137">
        [data-testid="stMainBlockContainer"] {
            padding-top: 1.35rem !important;
        }
        [class*="st-key-showcase_top_"] button {
            border: 1px solid transparent !important;
            background: transparent;
            border-radius: 12px !important;
            min-height: 2.65rem;
            font-weight: 650;
            transition: color .18s ease, background-color .18s ease, border-color .18s ease;
        }
        [class*="st-key-showcase_top_"] button:hover {
            color: #ffffff !important;
            background: #0065bd !important;
            border-color: #0065bd !important;
        }
        [class*="st-key-showcase_top_"] button[kind="primary"] {
            color: #ffffff !important;
            background: #0065bd !important;
            border-color: #0065bd !important;
        }
        [class*="st-key-showcase_auth_"] button {
            color: #0065bd !important;
            background: transparent !important;
            border: 1.5px solid #0065bd !important;
            border-radius: 12px !important;
            min-height: 2.65rem;
            font-weight: 650;
        }
        [class*="st-key-showcase_auth_"] button:hover {
            color: #ffffff !important;
            background: #0065bd !important;
        }
        [data-testid="stVerticalBlockBorderWrapper"] {
            border-radius: 16px !important;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )


def _render_header() -> str:
    active = st.session_state.get("showcase_top_nav_v2137", "Home")
    if active not in TOP_NAVIGATION:
        active = "Home"
        st.session_state["showcase_top_nav_v2137"] = active

    brand_col, nav_col, auth_col = st.columns(
        [1.35, 4.25, 1.65],
        gap="medium",
        vertical_alignment="center",
    )
    with brand_col:
        st.markdown(cloneone_logo_svg(width=205), unsafe_allow_html=True)
        st.caption(f"CloneOne {__version__}")
    with nav_col:
        nav_columns = st.columns(4, gap="small")
        for index, label in enumerate(TOP_NAVIGATION):
            nav_columns[index].button(
                label,
                type="primary" if active == label else "secondary",
                use_container_width=True,
                key=f"showcase_top_{label.lower()}_v2137",
                on_click=_set_state,
                args=("showcase_top_nav_v2137", label),
            )
    with auth_col:
        if is_authenticated():
            st.button(
                "Open Cloning Tools",
                use_container_width=True,
                key="showcase_auth_open_v2137",
                on_click=_open_surface,
                args=("cloning",),
            )
        else:
            login_col, signup_col = st.columns(2, gap="small")
            login_col.button(
                "Log in",
                use_container_width=True,
                disabled=not auth_is_configured(),
                key="showcase_auth_login_v2137",
                on_click=start_login,
            )
            signup_col.button(
                "Sign up",
                use_container_width=True,
                disabled=not auth_is_configured(),
                key="showcase_auth_signup_v2137",
                on_click=start_login,
                help="Account creation is handled by the configured identity provider.",
            )
    st.divider()
    return st.session_state.get("showcase_top_nav_v2137", active)


def _section_nav(items: tuple[tuple[str, str], ...], *, key: str, default: str) -> str:
    ids = [item[0] for item in items]
    if st.session_state.get(key) not in ids:
        st.session_state[key] = default
    active = st.session_state[key]
    columns = st.columns(len(items), gap="small")
    for index, (identifier, label) in enumerate(items):
        columns[index].button(
            label,
            type="primary" if active == identifier else "secondary",
            use_container_width=True,
            key=f"{key}_{identifier}_button_v2137",
            on_click=_set_state,
            args=(key, identifier),
        )
    return st.session_state.get(key, active)


def _render_overview() -> None:
    st.markdown("## CloneOne Overview")
    st.write(
        "CloneOne connects sequence preparation, cloning design, construct review and sequence "
        "confirmation while keeping every scientific step visible and independently usable."
    )
    rows = (
        (
            "Cloning Tools",
            "GOI optimization, cloning strategy, construct annotation, construct alignment and manual AI Review.",
        ),
        (
            "Basic Tools",
            "A unified workspace for sequence analysis, primers, mapping, molecular design, guides and databases.",
        ),
        (
            "Resources and databases",
            "Tutorials, downloads and future curated, versioned biological-part records.",
        ),
        (
            "Scientific guides",
            "Evidence-backed cloning, genome-integration and CRISPR-Cas guidance in later validated stages.",
        ),
        (
            "AI-assisted review",
            "Optional, manually initiated request previews that remain separate from deterministic results.",
        ),
    )
    left, right = st.columns(2, gap="large")
    for index, (title, description) in enumerate(rows):
        target = left if index % 2 == 0 else right
        with target, st.container(border=True):
            st.markdown(f"### {title}")
            st.write(description)


def _render_about() -> None:
    st.markdown("## About CloneOne")
    st.write(
        "CloneOne is a focused molecular-cloning workbench for preparing a gene of interest, "
        "planning common cloning strategies, reviewing the resulting construct and comparing the "
        "designed vector with sequencing data. Its purpose is to keep sequence changes and cloning "
        "intermediates visible in one connected workflow."
    )
    st.markdown("### What CloneOne provides")
    st.markdown(
        "- GOI preparation and expression-oriented sequence design.\n"
        "- Restriction cloning, Gibson Assembly, Golden Gate and homology/recombination workflows.\n"
        "- Annotated final-vector review with strand-aware plasmid maps.\n"
        "- Primer planning and expected-versus-sequenced vector confirmation.\n"
        "- Local project storage for selected outputs.\n"
        "- Optional, manually configured AI-review request previews."
    )
    st.markdown("### Scientific reliability")
    st.write(
        "Exact sequence operations are deterministic for the supplied input. Design outputs remain "
        "in-silico predictions and must be checked against the experimental system. CloneOne does not "
        "claim a universal accuracy percentage and is not a diagnostic or clinical system."
    )
    st.markdown("### Performance and scope")
    st.write(
        "CloneOne is designed for interactive CDS- and plasmid-scale work. Benchling and Geneious "
        "Prime cover broader organization-scale or bioinformatics use cases; this comparison describes "
        "scope rather than declaring one platform universally superior."
    )


def _render_home() -> None:
    section = _section_nav(
        (("overview", "CloneOne Overview"), ("about", "About")),
        key="showcase_home_section_v2137",
        default="overview",
    )
    if section == "about":
        _render_about()
    else:
        _render_overview()


def _workspace_card(title: str, description: str, surface: str, button_label: str) -> None:
    with st.container(border=True):
        st.markdown(f"## {title}")
        st.write(description)
        st.button(
            button_label,
            type="primary",
            use_container_width=True,
            key=f"showcase_open_{surface}_v2137",
            on_click=_open_surface,
            args=(surface,),
        )
        if not is_authenticated():
            st.caption("Free use — login required before opening project directories or tools.")


def _render_tools() -> None:
    st.markdown("## Tools")
    st.write("Choose the scientific workspace that matches your task.")
    basic_col, cloning_col = st.columns(2, gap="large")
    with basic_col:
        _workspace_card(
            "Basic Tools",
            "Open the unified Basic Tools workspace for sequence analysis, primers, mapping, "
            "molecular design, scientific guides and the future parts database.",
            "basic",
            "Open Basic Tools",
        )
    with cloning_col:
        _workspace_card(
            "Cloning Tools",
            "Open the established CloneOne workflow for GOI optimization, cloning, construct "
            "annotation, alignment and optional AI Review.",
            "cloning",
            "Open Cloning Tools",
        )


def _render_tutorial() -> None:
    tutorial_main, tutorial_side = st.columns([3.7, 1.15], gap="large")
    with tutorial_main:
        st.markdown("## Tutorial")
        st.markdown(
            "1. Explore CloneOne from the public showcase.\n"
            "2. Log in and choose Basic Tools or Cloning Tools.\n"
            "3. Create or explicitly select a project directory.\n"
            "4. Open the required scientific tool.\n"
            "5. Review, export or save results to the active project."
        )
        st.info("Installation instructions and release files are kept in Resources → Downloads.")
    with tutorial_side:
        with st.container(border=True):
            st.markdown("### Google Ads")
            st.caption("Reserved advertisement space")
            st.write("This right-column area does not overlap tutorial text or navigation.")
        with st.container(border=True):
            st.markdown("### Newsletter & blog")
            st.caption("Release notes, tutorials and research-oriented workflow articles.")
            st.text_input(
                "Newsletter email",
                placeholder="Newsletter signup coming soon",
                disabled=True,
                key="showcase_newsletter_v2137",
            )


def _render_install_guide() -> None:
    st.markdown("### How to install")
    platform = _section_nav(
        (
            ("windows", "Windows"),
            ("macos", "macOS"),
            ("linux", "Linux"),
            ("source", "Python / source"),
        ),
        key="showcase_install_platform_v2137",
        default="windows",
    )
    guidance = {
        "windows": "Download the signed Windows installer, open it and follow the setup wizard.",
        "macos": "Choose the Apple Silicon or Intel build, then move CloneOne into Applications.",
        "linux": "Download the Linux package, mark it executable when required and launch it.",
        "source": "Create a Python 3.12 virtual environment and install the CloneOne source package.",
    }
    st.write(guidance[platform])


def _render_downloads() -> None:
    st.markdown("## Downloads")
    section = _section_nav(
        (("releases", "CloneOne downloads"), ("install", "How to install")),
        key="showcase_download_section_v2137",
        default="releases",
    )
    if section == "install":
        _render_install_guide()
        return
    for item in configured_downloads():
        with st.container(border=True):
            st.markdown(f"**{item['label']}**")
            st.caption(str(item["artifact"]))
            st.link_button(
                "Open download",
                str(item["url"]),
                disabled=not bool(item["available"]),
                use_container_width=True,
                icon=":material/download:",
            )
            if not item["available"]:
                st.caption("Coming soon — the official release link is not configured.")


def _render_resources() -> None:
    section = _section_nav(
        (("tutorial", "Tutorial"), ("downloads", "Downloads")),
        key="showcase_resources_section_v2137",
        default="tutorial",
    )
    if section == "downloads":
        _render_downloads()
    else:
        _render_tutorial()


def _render_contact() -> None:
    st.markdown("## Contact & Support")
    support_url = str(os.getenv("CLONEONE_SUPPORT_URL", "") or "").strip()
    support_email = str(os.getenv("CLONEONE_SUPPORT_EMAIL", "") or "").strip()
    if support_url.startswith(("https://", "http://")):
        st.link_button("Open official support", support_url, icon=":material/support_agent:")
    if support_email:
        st.write(f"Support email: {support_email}")
    if not support_url and not support_email:
        st.info("The official online contact channel has not been published yet.")
    st.caption(
        "Do not include passwords, API keys, unpublished sequences or confidential project files in "
        "a support request."
    )


def _render_faq() -> None:
    st.markdown("## FAQ & Comments")
    with st.expander("Do I have to use the tools in order?", expanded=True):
        st.write("No. Each scientific tool remains independently usable.")
    with st.expander("Why is no project selected when CloneOne starts?"):
        st.write("CloneOne requires the user to create or select a project explicitly.")
    with st.expander("Where are the installation instructions?"):
        st.write("Open Resources → Downloads → How to install.")
    with st.expander("Does CloneOne store my password?"):
        st.write("No. Login and account security are handled by the configured identity provider.")


def _render_support() -> None:
    section = _section_nav(
        (("contact", "Contact & Support"), ("faq", "FAQ & Comments")),
        key="showcase_support_section_v2137",
        default="contact",
    )
    if section == "faq":
        _render_faq()
    else:
        _render_contact()


def render_showcase() -> None:
    _showcase_css()
    active = _render_header()
    if active == "Tools":
        _render_tools()
    elif active == "Resources":
        _render_resources()
    elif active == "Support":
        _render_support()
    else:
        _render_home()
