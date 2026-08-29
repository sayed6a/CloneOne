"""Public CloneOne showcase and unified Tools entry interface."""

from __future__ import annotations

import hashlib
import os

import streamlit as st

from branding import cloneone_logo_svg
from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.distribution import configured_downloads
from cloneone.learning import COURSE_TRACKS, CourseTrack, get_course
from cloneone.legal import OPERATOR_ADDRESS, OPERATOR_NAME, SUPPORT_EMAIL

TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")

HOME_SECTIONS = (
    ("cloning", "Cloning Tools", "Move from GOI preparation through cloning, final-construct validation, primers and optional AI review."),
    ("basic", "Basic Tools", "Analyze sequences, design primers, map constructs and plan molecular designs with validated engines."),
    ("resources", "Resources", "Use the public tutorial, installation guidance and official release downloads."),
    ("databases", "Databases", "Inspect curated, versioned biological-part records and their provenance and evidence status."),
    ("guides", "Scientific Guides", "Compare cloning, genome-integration and CRISPR systems with evidence-labelled limitations."),
    ("learning", "Learning & Courses", "Follow structured molecular-biology learning tracks from sequence retrieval to construct confirmation."),
    ("about", "About CloneOne", "Understand CloneOne's scientific scope, public-service model and validation boundaries."),
)


def _stable_key(value: str) -> str:
    return hashlib.sha1(value.encode("utf-8")).hexdigest()[:10]


def _set_state(key: str, value: str) -> None:
    st.session_state[key] = value


def _open_tools(workspace: str, target: str = "") -> None:
    """Open one contextual view inside the single public Tools surface."""
    clear_all_session_data(st.session_state, preserve_navigation=False)
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = workspace
    if workspace == "basic":
        st.session_state["basic_tools_active_v2137"] = target or "ORF Finder"
    elif target:
        st.session_state["workflow_tabs"] = target


def _showcase_css() -> None:
    st.markdown(
        """
        <style id="cloneone-showcase-v2150">
        [data-testid="stMainBlockContainer"] { padding-top: 1.35rem !important; }
        [class*="st-key-showcase_top_"] button {
            border: 1px solid transparent !important; background: transparent;
            border-radius: 12px !important; min-height: 2.65rem; font-weight: 650;
            transition: color .18s ease, background-color .18s ease, border-color .18s ease;
        }
        [class*="st-key-showcase_top_"] button:hover,
        [class*="st-key-showcase_top_"] button[kind="primary"] {
            color: #ffffff !important; background: #0065bd !important; border-color: #0065bd !important;
        }
        [class*="st-key-showcase_launch_"] button,
        [class*="st-key-home_card_"] button {
            color: #0065bd !important; background: transparent !important;
            border: 1.5px solid #0065bd !important; border-radius: 12px !important;
            min-height: 2.65rem; font-weight: 650;
        }
        [class*="st-key-showcase_launch_"] button:hover,
        [class*="st-key-home_card_"] button:hover {
            color: #ffffff !important; background: #0065bd !important;
        }
        [data-testid="stVerticalBlockBorderWrapper"] {
            border-radius: 18px !important; border-color: rgba(0,101,189,.22) !important;
        }
        .cloneone-section-kicker {
            color:#0065bd; font-weight:700; letter-spacing:.08em;
            text-transform:uppercase; font-size:.78rem;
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
    brand_col, nav_col, launch_col = st.columns([1.35, 4.25, 1.65], gap="medium", vertical_alignment="center")
    with brand_col:
        st.markdown(cloneone_logo_svg(width=190), unsafe_allow_html=True)
        st.caption(f"CloneOne {__version__}")
    with nav_col:
        nav_columns = st.columns(4, gap="small")
        for index, label in enumerate(TOP_NAVIGATION):
            nav_columns[index].button(
                label,
                type="primary" if active == label else "secondary",
                width="stretch",
                key=f"showcase_top_{label.lower()}_v2137",
                on_click=_set_state,
                args=("showcase_top_nav_v2137", label),
            )
    with launch_col:
        st.button(
            "Open Tools",
            width="stretch",
            key="showcase_launch_tools_v2150",
            on_click=_set_state,
            args=("showcase_top_nav_v2137", "Tools"),
            help="All public CloneOne tools are available without an account.",
        )
    st.divider()
    return st.session_state.get("showcase_top_nav_v2137", active)


def _render_about() -> None:
    st.markdown("## About CloneOne")
    st.write(
        "CloneOne is a focused molecular-cloning and sequence-analysis workbench. It keeps sequence "
        "changes, method settings, predicted results, evidence and downloadable outputs visible across "
        "a connected workflow. The public service is free, advertising-free and open without login."
    )
    st.markdown("### What CloneOne provides")
    st.markdown(
        "- GOI preparation and expression-oriented sequence design.\n"
        "- Restriction cloning, Gibson Assembly, Golden Gate and recombination planning.\n"
        "- Final-construct review, annotation, maps and primer design.\n"
        "- Sequence operations, ORF analysis, translation, mapping, CRISPR planning and scientific guides.\n"
        "- Memory-only public input handling with explicit downloads instead of server-side projects."
    )
    st.markdown("### Scientific reliability and scope")
    st.write(
        "Exact sequence operations are deterministic for the supplied input. Primer designs, ORF "
        "ranking, motif matches, cloning plans and protein-property calculations remain in-silico "
        "results with method-specific assumptions. They require experimental review and validation; "
        "CloneOne is not a diagnostic or clinical system."
    )


def _course_button(course: CourseTrack) -> None:
    st.markdown(f"#### {course.title}")
    st.caption(course.category)
    st.write(course.summary)
    st.button(
        "Open course outline",
        width="stretch",
        key=f"home_course_{_stable_key(course.course_id)}_v2150",
        on_click=_set_state,
        args=("showcase_course_v2150", course.course_id),
    )


def _render_course_detail(course_id: str) -> None:
    course = get_course(course_id)
    st.divider()
    st.markdown('<div class="cloneone-section-kicker">Course outline</div>', unsafe_allow_html=True)
    st.markdown(f"## {course.title}")
    st.write(course.summary)
    left, right = st.columns(2, gap="large")
    with left:
        st.markdown("### Learning objectives")
        st.markdown("\n".join(f"- {item}" for item in course.objectives))
        st.markdown("### Selection guidance")
        st.markdown("\n".join(f"- {item}" for item in course.selection_guidance))
    with right:
        st.markdown("### Common problems")
        st.markdown("\n".join(f"- {item}" for item in course.common_problems))
        st.markdown("### Interpreting results")
        st.write(course.interpretation)
    st.warning(course.safety)
    st.markdown("### Related CloneOne tools")
    st.write(" · ".join(course.related_tools))
    st.markdown("### Authoritative starting references")
    for reference in course.references:
        st.markdown(f"- [{reference.title}]({reference.url})")


def _render_learning() -> None:
    st.markdown("## Learning & Courses")
    st.write(
        "Explore conceptual learning tracks, method-selection guidance and authoritative starting "
        "references. These outlines do not replace supervised laboratory training or a validated protocol."
    )
    for start in range(0, len(COURSE_TRACKS), 3):
        columns = st.columns(3, gap="medium")
        for column, course in zip(columns, COURSE_TRACKS[start : start + 3], strict=False):
            with column, st.container(border=True):
                _course_button(course)
    selected = st.session_state.get("showcase_course_v2150", COURSE_TRACKS[0].course_id)
    if selected not in {course.course_id for course in COURSE_TRACKS}:
        selected = COURSE_TRACKS[0].course_id
    _render_course_detail(selected)


def _render_home_detail(section: str) -> None:
    st.divider()
    if section == "about":
        _render_about()
        return
    if section == "learning":
        _render_learning()
        return
    details = {
        "cloning": ("Cloning Tools", "A connected workflow for GOI Optimization, GOI Cloning, Final Construct Validation, Suggested Cloning Primers, AI Review and post-application sequence confirmation.", "cloning", "GOI Optimization Tool"),
        "basic": ("Basic Tools", "Independent sequence, primer, mapping, molecular-design and CRISPR tools that use shared input, coordinate, provenance and result contracts.", "basic", "ORF Finder"),
        "resources": ("Resources", "Tutorial and download information are displayed together on one continuous Resources page.", "showcase", "Resources"),
        "databases": ("Databases", "The Biological Parts Database exposes curated records with stable identifiers, versions, source references, compatibility notes and review status.", "basic", "Biological Parts Database"),
        "guides": ("Scientific Guides", "Evidence-labelled guides compare cloning strategies, genome-integration approaches and CRISPR systems without presenting predictions as experimental facts.", "basic", "Cloning Strategy Guide"),
    }
    title, description, workspace, target = details[section]
    st.markdown(f"## {title}")
    st.write(description)
    if workspace == "showcase":
        st.button("Open Resources", type="primary", key=f"home_detail_{section}_v2150", on_click=_set_state, args=("showcase_top_nav_v2137", target))
    else:
        st.button(f"Open {title}", type="primary", key=f"home_detail_{section}_v2150", on_click=_open_tools, args=(workspace, target))


def _render_home() -> None:
    st.markdown('<div class="cloneone-section-kicker">Public molecular design workspace</div>', unsafe_allow_html=True)
    st.markdown("# CloneOne Overview")
    st.write(
        "Explore CloneOne by section. Select a card to see what it contains, then open the relevant "
        "workspace when ready. No login, subscription, payment or advertising is required."
    )
    for start in range(0, len(HOME_SECTIONS), 3):
        columns = st.columns(3, gap="medium")
        for column, (identifier, title, description) in zip(columns, HOME_SECTIONS[start : start + 3], strict=False):
            with column, st.container(border=True):
                st.markdown(f"### {title}")
                st.write(description)
                st.button("Explore", width="stretch", key=f"home_card_{identifier}_v2150", on_click=_set_state, args=("showcase_home_detail_v2150", identifier))
    selected = st.session_state.get("showcase_home_detail_v2150", "cloning")
    if selected not in {item[0] for item in HOME_SECTIONS}:
        selected = "cloning"
    _render_home_detail(selected)


def _tool_card(title: str, description: str, workspace: str, target: str) -> None:
    with st.container(border=True):
        st.markdown(f"### {title}")
        st.write(description)
        st.button(
            f"Open {title}", type="primary", width="stretch",
            key=f"showcase_tool_{_stable_key(title + target)}_v2150",
            on_click=_open_tools, args=(workspace, target),
        )


def _render_tools() -> None:
    st.markdown("# Tools")
    st.write(
        "All scientific workspaces are organized inside one Tools area. Inputs and calculated results "
        "remain in the current session and are cleared when the tool is reset or the session expires."
    )
    basic_launch, cloning_launch = st.columns(2, gap="large")
    with basic_launch, st.container(border=True):
        st.markdown("### Basic Tools")
        st.write("Open the independent sequence-analysis, primer, mapping and molecular-design tools.")
        st.button(
            "Open Basic Tools",
            type="primary",
            width="stretch",
            key="showcase_open_basic_v2137",
            on_click=_open_tools,
            args=("basic", "ORF Finder"),
        )
    with cloning_launch, st.container(border=True):
        st.markdown("### Cloning Tools")
        st.write("Open the connected cloning and final-construct workflow.")
        st.button(
            "Open Cloning Tools",
            type="primary",
            width="stretch",
            key="showcase_open_cloning_v2137",
            on_click=_open_tools,
            args=("cloning", "GOI Optimization Tool"),
        )
    st.markdown("## Basic Tools")
    basic_columns = st.columns(3, gap="medium")
    basic_cards = (
        ("Sequence Analysis", "ORFs, translation and strand operations.", "ORF Finder"),
        ("Primers & Mapping", "Primer design, restriction mapping and plasmid maps.", "Design Primers"),
        ("Molecular Design", "Plasmid design and CRISPR guide discovery.", "Design Plasmid"),
    )
    for column, (title, description, target) in zip(basic_columns, basic_cards, strict=True):
        with column:
            _tool_card(title, description, "basic", target)
    st.markdown("## Cloning Tools")
    _tool_card("Cloning Workflow", "GOI optimization, cloning, final-construct validation, suggested primers and AI Review.", "cloning", "GOI Optimization Tool")
    guides, database = st.columns(2, gap="large")
    with guides:
        st.markdown("## Scientific Guides")
        _tool_card("Scientific Guides", "Cloning, genome-integration and CRISPR system-selection guidance.", "basic", "Cloning Strategy Guide")
    with database:
        st.markdown("## Databases")
        _tool_card("Biological Parts Database", "Curated, versioned biological parts and evidence records.", "basic", "Biological Parts Database")
    st.markdown("## Post-application Tools")
    _tool_card("Sequenced Construct Validation", "Compare the expected final construct with Sanger reads or assembled sequence data.", "cloning", "Sequenced Construct Validation")


def _render_tutorial() -> None:
    st.markdown("## Tutorial")
    st.markdown(
        "1. Open **Tools** and choose the relevant workspace.\n"
        "2. Paste a sequence or upload an accepted file.\n"
        "3. Select scientific settings manually and run the calculation.\n"
        "4. Review warnings, evidence, methods and limitations.\n"
        "5. Download results before resetting the tool or closing the application."
    )
    st.info(f"CloneOne {__version__} has no Project Directory or permanent input storage. Resetting a tool clears its inputs and results.")


def _render_install_guide() -> None:
    st.markdown("### How to install")
    st.write("The public Streamlit application needs no installation. Optional local methods are listed below.")
    platforms = (
        ("Windows", "Download the official Windows package when available, open it and follow the signed installer."),
        ("macOS", "Choose the build matching Apple silicon or Intel when an official macOS package is published."),
        ("Linux", "Use the official Linux package when available and follow the release-specific instructions."),
        ("Python / source", "Create a Python 3.12 virtual environment, install the source package, then run `cloneone`."),
    )
    for title, guidance in platforms:
        with st.container(border=True):
            st.markdown(f"#### {title}")
            st.write(guidance)
            if title == "Python / source":
                st.code("python -m venv .venv\nsource .venv/bin/activate\npython -m pip install -e .\ncloneone", language="bash")


def _render_downloads() -> None:
    st.markdown("## Downloads")
    for item in configured_downloads():
        with st.container(border=True):
            st.markdown(f"**{item['label']}**")
            st.caption(str(item["artifact"]))
            st.link_button("Open download", str(item["url"]), disabled=not bool(item["available"]), width="stretch", icon=":material/download:")
            if not item["available"]:
                st.caption("Coming soon — the official release link is not configured.")
    _render_install_guide()


def _render_resources() -> None:
    st.markdown("# Resources")
    _render_tutorial()
    st.divider()
    _render_downloads()


def _render_contact() -> None:
    st.markdown("## Contact & Support")
    support_url = str(os.getenv("CLONEONE_SUPPORT_URL", "") or "").strip()
    support_email = str(os.getenv("CLONEONE_SUPPORT_EMAIL", SUPPORT_EMAIL) or SUPPORT_EMAIL).strip()
    if support_url.startswith(("https://", "http://")):
        st.link_button("Open official support", support_url, icon=":material/support_agent:")
    st.markdown(f"Email: [{support_email}](mailto:{support_email})")
    st.caption("Do not include passwords, API keys, unpublished sequences or confidential project files in a support request.")


def _render_faq() -> None:
    st.markdown("## FAQ")
    questions = (
        ("Do I have to use the tools in order?", "No. Each Basic Tool is independently usable; the Cloning Workflow also preserves explicit handoffs."),
        ("Where is Project Directory?", "Project Directory is disabled. CloneOne does not save uploaded files or calculated results on the server."),
        ("Where are the installation instructions?", "They appear directly under Resources → Downloads."),
        ("Do I need an account?", "No. The public release has no login, payment or advertising system."),
        ("What are the upload limits?", "Gene/insert and plasmid/vector files are limited to 1 MB each; genome files to 25 MB; all uploads together to 30 MB per session."),
    )
    for question, answer in questions:
        st.markdown(f"### {question}")
        st.write(answer)


def _render_impressum() -> None:
    st.markdown("### Legal notice / Impressum")
    st.write(f"Operator: **{OPERATOR_NAME}**")
    if OPERATOR_ADDRESS:
        st.write(OPERATOR_ADDRESS)
    else:
        st.warning("A legally serviceable operator address must be confirmed and added before public launch.")
    st.markdown(f"Email: [{SUPPORT_EMAIL}](mailto:{SUPPORT_EMAIL})")


def _render_privacy() -> None:
    st.markdown("### Privacy information")
    st.markdown(
        "- CloneOne provides no accounts, advertising, payments or operator-added analytics.\n"
        "- Uploaded files and pasted sequences are processed in the current Streamlit session.\n"
        "- CloneOne does not intentionally write user sequences or results to persistent storage.\n"
        "- Tool reset and Clear all session data remove the application's references to those values.\n"
        "- Streamlit Community Cloud may process technical connection information under its policies.\n"
        "- Do not upload identifiable human genetic, patient, clinical, confidential or proprietary data."
    )
    st.caption("Closing the browser disconnects the session. Server cleanup follows the host's disconnected-session lifecycle and is not a cryptographic physical-memory erasure guarantee.")


def _render_terms() -> None:
    st.markdown("### Terms of use")
    st.markdown(
        "- CloneOne is a free research application.\n"
        "- Users must have the right to process every submitted sequence.\n"
        "- The service must not be used for clinical diagnosis, patient management or regulated decisions.\n"
        "- Users must review calculations and validate experimental designs.\n"
        "- Availability is not guaranteed; hosted sessions may end."
    )


def _render_scientific_disclaimer() -> None:
    st.markdown("### Scientific disclaimer")
    st.write("Exact sequence transformations are deterministic for the supplied input. ORF ranking, motif matches, primer designs, cloning plans and protein-property calculations remain in-silico results and do not establish biological function, safety, efficacy or experimental success.")


def _render_legal() -> None:
    st.markdown("## Legal & Privacy")
    _render_impressum()
    _render_privacy()
    _render_terms()
    _render_scientific_disclaimer()


def _render_support() -> None:
    st.markdown("# Support")
    _render_contact()
    st.divider()
    _render_faq()
    st.divider()
    _render_legal()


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
