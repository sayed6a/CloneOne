"""Public CloneOne showcase and unified Tools entry interface."""

from __future__ import annotations

import hashlib
import os

from cloneone.ui.i18n import st

from cloneone.ui.navigation_state import change_view, request_top
from cloneone.ui.workspace import render_workspace
from branding import cloneone_logo_svg
from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.learning import COURSE_TRACKS, CourseTrack, course_lessons, get_course
from cloneone.legal import (
    ADMIN_EMAIL,
    CONTACT_EMAIL,
    OPERATOR_ADDRESS,
    OPERATOR_NAME,
    PRIVACY_EMAIL,
    SUPPORT_EMAIL,
)
from cloneone.public_tools import BASIC_TOOL_DOMAINS, basic_tool_groups
from cloneone.security import RateLimitExceeded, enforce_session_rate_limit
from cloneone.support_comments import (
    CommentServiceError,
    is_configured,
    published_comments,
    submit_comment,
)
from cloneone.ui.scientific_guides import (
    render_cloning_strategy_guide,
    render_crispr_system_guide,
    render_genome_integration_guide,
)

TOP_NAVIGATION = ("Workspace", "Home", "Tools", "Resources", "Support")

HOME_SECTIONS = (
    (
        "cloning",
        "Cloning Workflow Guide",
        "Move from GOI preparation through cloning, final-construct validation, primers and optional AI review.",
    ),
    (
        "basic",
        "Basic Tool Guide",
        "Analyze sequences, design primers, map constructs and plan molecular designs with validated engines.",
    ),
    (
        "guides",
        "Scientific Guides",
        "Select evidence-linked cloning, genome-integration and CRISPR guidance with clearly stated limitations.",
    ),
    (
        "learning",
        "Learning & Courses",
        "Follow structured molecular-biology learning tracks from sequence retrieval to construct confirmation.",
    ),
    (
        "about",
        "About CloneOne",
        "Understand CloneOne's scientific scope, public-service model and validation boundaries.",
    ),
)


def _stable_key(value: str) -> str:
    return hashlib.sha1(value.encode("utf-8")).hexdigest()[:10]


def _set_state(key: str, value: str) -> None:
    change_view(key, value)


def _open_tools(workspace: str, target: str = "", domain: str = "") -> None:
    """Open one contextual view inside the single public Tools surface."""
    if target not in {"RNA Expression Cloning", "RNA Final Construct Validation"}:
        clear_all_session_data(st.session_state, preserve_navigation=False)
    else:
        st.session_state["rna_workflow_stage"]="final" if target=="RNA Final Construct Validation" else "cloning"
    request_top()
    st.session_state["cloneone_surface_v2137"] = "tools"
    st.session_state["cloneone_tools_workspace_v2150"] = workspace
    if workspace == "basic":
        if domain in BASIC_TOOL_DOMAINS:
            st.session_state["basic_tools_domain_v2190"] = domain
        st.session_state["basic_tools_active_v2137"] = target or "ORF Finder"
    elif target:
        st.session_state["workflow_tabs"] = target


def _open_resource(page: str) -> None:
    if st.session_state.get("showcase_top_nav_v2137", "Home") == "Home":
        st.session_state["showcase_home_guide"] = page
    else:
        st.session_state["showcase_resources_page_v2162"] = page
    request_top()


def _open_workspace_guide(page: str) -> None:
    """Open existing guidance without presenting it as a design engine."""
    change_view("showcase_top_nav_v2137", "Resources")
    st.session_state["showcase_resources_page_v2162"] = page


def _showcase_css() -> None:
    st.markdown(
        """
        <style id="cloneone-showcase-v2160">
        [data-testid="stMainBlockContainer"] { padding-top: 1.35rem !important; }
        [class*="st-key-showcase_top_"] button {
            border: 1px solid transparent !important; background: transparent;
            border-radius: 12px !important; min-height: 2.65rem; font-weight: 650;
            transition: color .18s ease, background-color .18s ease, border-color .18s ease;
        }
        [class*="st-key-showcase_top_"] button:hover,
        [class*="st-key-showcase_top_"] button[kind="primary"] {
            color: #ffffff !important; background: var(--co-active,#0065bd) !important; border-color: var(--co-active,#0065bd) !important;
        }
        [class*="st-key-home_card_"] button {
            color: var(--co-accent,#0065bd) !important; background: transparent !important;
            border: 1.5px solid var(--co-border,#0065bd) !important; border-radius: 12px !important;
            min-height: 2.65rem; font-weight: 650;
        }
        [class*="st-key-home_card_"] button:hover {
            color: #ffffff !important; background: var(--co-active,#0065bd) !important;
        }
        [data-testid="stVerticalBlockBorderWrapper"] {
            border-radius: 18px !important; border-color: rgba(0,101,189,.22) !important;
        }
        .cloneone-section-kicker {
            color:var(--co-accent,#0065bd); font-weight:700; letter-spacing:.08em;
            text-transform:uppercase; font-size:.78rem;
        }
        </style>
        """,
        unsafe_allow_html=True,
    )


def _render_header() -> str:
    st.session_state.setdefault("showcase_top_nav_v2137", "Workspace")
    active = st.session_state.get("showcase_top_nav_v2137", "Workspace")
    if active not in TOP_NAVIGATION:
        active = "Workspace"
        st.session_state["showcase_top_nav_v2137"] = active
    brand_col, nav_col = st.columns([1.35, 5.9], gap="medium", vertical_alignment="center")
    with brand_col:
        st.markdown(cloneone_logo_svg(width=190), unsafe_allow_html=True)
        st.caption(f"CloneOne {__version__}")
    with nav_col:
        nav_columns = st.container(key='cloneone_main_navigation').columns(len(TOP_NAVIGATION), gap="small")
        for index, label in enumerate(TOP_NAVIGATION):
            nav_columns[index].button(
                label,
                type="primary" if active == label else "secondary",
                width="stretch",
                key=f"showcase_top_{label.lower()}_v2137",
                on_click=_set_state,
                args=("showcase_top_nav_v2137", label),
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
    st.markdown("### Short course")
    for lesson_title, lesson_body in course_lessons(course.course_id):
        with st.container(border=True):
            st.markdown(f"#### {lesson_title}")
            st.write(lesson_body)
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
    selected = st.session_state.get("showcase_course_v2150")
    if selected in {course.course_id for course in COURSE_TRACKS}:
        st.button(
            "Back to Learning & Courses",
            icon=":material/arrow_back:",
            key="learning_back_v2162",
            on_click=_set_state,
            args=("showcase_course_v2150", ""),
        )
        _render_course_detail(selected)
        return
    for start in range(0, len(COURSE_TRACKS), 3):
        columns = st.columns(3, gap="medium")
        for column, course in zip(columns, COURSE_TRACKS[start : start + 3], strict=False):
            with column, st.container(border=True):
                _course_button(course)


def _render_home_detail(section: str) -> None:
    guide=st.session_state.get("showcase_home_guide")
    views={"Cloning Strategy Guide":render_cloning_strategy_guide,
           "Genome Integration Guide":render_genome_integration_guide,
           "CRISPR-Cas System Guide":render_crispr_system_guide}
    if section=="guides" and guide in views:
        st.button("Back to Scientific Guides",key="home_guide_back",on_click=_set_state,args=("showcase_home_guide",""))
        views[guide]()
        return
    st.button(
        "Back to CloneOne Overview",
        icon=":material/arrow_back:",
        key="home_detail_back_v2160",
        on_click=_set_state,
        args=("showcase_home_page_v2160", "overview"),
    )
    if section == "about":
        _render_about()
        return
    if section == "learning":
        _render_learning()
        return
    if section == "cloning":
        st.markdown("## Cloning Workflow Guide")
        st.write(
            "CloneOne's connected cloning workflow preserves explicit sequence hand-offs while keeping "
            "every method choice under the user's control. This page explains the workflow; it does not "
            "start a tool or transfer data."
        )
        stages = (
            (
                "GOI Optimization",
                "Reviews the coding sequence, translation context and expression-oriented choices before cloning.",
            ),
            (
                "GOI Cloning",
                "Plans the selected assembly method and records the vector, insert, junctions and expected construct.",
            ),
            (
                "Final Construct Validation",
                "Checks the transferred final construct, translation, features and map without asking for the same sequence again.",
            ),
            (
                "Suggested Cloning Primers",
                "Reports each primer pair together with its amplicon, size, melting temperature and design checks.",
            ),
            (
                "AI Review",
                "Creates an optional, consent-based review preview; it does not automatically choose a model or transmit data.",
            ),
            (
                "Sequenced Construct Validation",
                "Post-application analysis compares the expected construct with sequencing evidence.",
            ),
        )
        for title, description in stages:
            st.markdown(f"### {title}")
            st.write(description)
        st.info(
            "Workflow data move only through explicit in-session hand-offs and are cleared when the session is reset or expires."
        )
        return
    if section == "basic":
        st.markdown("## Basic Tool Guide")
        st.write(
            "Each Basic Tool can be used independently. Prokaryotic Analysis keeps the established "
            "bacterial sequence tools together; Eukaryotic Analysis adds mammalian, insect, yeast and "
            "Pichia-aware interpretation while reusing shared primer, mapping and design engines. This "
            "guide is informational and contains no launch actions."
        )
        tools = (
            (
                "ORF Finder",
                "Enumerates and ranks six-frame ORF candidates while keeping predictions separate from direct calculations.",
            ),
            (
                "Translate",
                "Translates selected DNA or RNA frames using an explicit NCBI genetic code.",
            ),
            (
                "Eukaryotic CDS & Transcript Analysis",
                "Lists imported exon/intron structures or bounded raw-sequence splice hypotheses, joins model exons, supports GenPept .gp annotations and translates only after manual selection.",
            ),
            (
                "Protein Targeting & Secretion Analysis",
                "Screens explicit protein motifs and hydrophobic regions without claiming model-based localization.",
            ),
            (
                "Complement and Reverse",
                "Calculates complement, reverse and reverse-complement sequences with IUPAC support.",
            ),
            (
                "Design Primers",
                "Designs and evaluates detection, cloning, qPCR, probe and sequencing primers.",
            ),
            (
                "Find Restriction Sites & Map",
                "Finds enzyme recognition sites and maps them on linear or circular DNA.",
            ),
            (
                "Illustrate Plasmid/Vector/Multiple CDS",
                "Draws annotated linear or circular illustrations from sequence features.",
            ),
            (
                "Design and Generate Plasmid/Vector",
                "Builds a host- and purpose-aware draft from explicit user-supplied sequences.",
            ),
            (
                "Eukaryotic Expression Cassette Validator",
                "Checks coordinate-assigned modules against transient, integrating, episomal or baculovirus-transfer intent.",
            ),
            (
                "CRISPR-Cas Guide RNA and PAM Finder",
                "Finds candidates using system-specific PAM or PFS rules and reports limitations.",
            ),
        )
        for title, description in tools:
            st.markdown(f"### {title}")
            st.write(description)
        st.warning(
            "In-silico results require review and experimental validation; CloneOne does not establish biological function or safety."
        )
        return
    if section == "resources":
        st.markdown("## Resources guide")
        st.write(
            "Resources provides a continuous public tutorial for choosing inputs, reviewing settings, "
            "interpreting evidence labels and preserving scientific results before a session ends. "
            "CloneOne distribution downloads and installation instructions are not included."
        )
        return
    if section == "guides":
        st.markdown("## Scientific Guides:")
        st.write(
            "The three guide collections cover cloning strategy, genome integration and CRISPR-Cas "
            "system selection. Each collection uses one strategy selector and displays the selected "
            "evidence-linked guide directly below it, including limitations and CloneOne support status."
        )
        st.info(
            "Guides are educational references. They contain no method ranking, tool launch, data hand-off, save or download action."
        )
        for title in (
            "Cloning Strategy Guide",
            "Genome Integration Guide",
            "CRISPR-Cas System Guide",
        ):
            st.button(
                title,
                key=f"home_resource_{_stable_key(title)}_v2163",
                on_click=_open_resource,
                args=(title,),
            )


def _render_home() -> None:
    page = st.session_state.get("showcase_home_page_v2160", "overview")
    if page != "overview" and page in {item[0] for item in HOME_SECTIONS}:
        _render_home_detail(page)
        return
    st.markdown(
        '<div class="cloneone-section-kicker">Public molecular design workspace</div>',
        unsafe_allow_html=True,
    )
    st.markdown("# CloneOne Overview")
    st.write(
        "Explore CloneOne by section. Select a card to see what it contains, then open the relevant "
        "workspace when ready. No login, subscription, payment or advertising is required."
    )
    for start in range(0, len(HOME_SECTIONS), 3):
        columns = st.columns(3, gap="medium")
        for column, (identifier, title, description) in zip(
            columns, HOME_SECTIONS[start : start + 3], strict=False
        ):
            with column, st.container(border=True):
                st.markdown(f"### {title}")
                st.write(description)
                st.button(
                    "Explore",
                    width="stretch",
                    key=f"home_card_{identifier}_v2160",
                    on_click=_set_state,
                    args=("showcase_home_page_v2160", identifier),
                )


def _tool_card(title: str, description: str, workspace: str, target: str) -> None:
    with st.container(border=True):
        st.markdown(f"### {title}")
        st.write(description)
        st.button(
            f"Open {title}",
            type="primary",
            width="stretch",
            key=f"showcase_tool_{_stable_key(title + target)}_v2150",
            on_click=_open_tools,
            args=(workspace, target),
        )


def _render_tools() -> None:
    st.markdown("# Tools")
    st.write(
        "All scientific workspaces are organized inside one Tools area. Inputs and calculated results "
        "remain in the current session and are cleared when the tool is reset or the session expires."
    )
    basic_column, cloning_column = st.columns(2, gap="large")
    with basic_column, st.container(border=True):
        st.markdown("### Basic Tools")
        st.write("Choose one independent analysis or design tool.")
        domain_key = "showcase_basic_domain_v2190"
        if st.session_state.get(domain_key) not in BASIC_TOOL_DOMAINS:
            st.session_state[domain_key] = st.session_state.get(
                "basic_tools_domain_v2190", BASIC_TOOL_DOMAINS[0]
            )
        domain = st.segmented_control(
            "Biological group",
            BASIC_TOOL_DOMAINS,
            key=domain_key,
            width="stretch",
        )
        if domain not in BASIC_TOOL_DOMAINS:
            domain = BASIC_TOOL_DOMAINS[0]
        st.caption(
            "Bacterial sequence and vector analysis."
            if domain == "Prokaryotic Analysis"
            else "Mammalian, insect, yeast and Pichia sequence and vector analysis."
        )
        for heading, tools in basic_tool_groups(domain):
            st.markdown(f"#### {heading}")
            for tool in tools:
                st.button(
                    tool.display_name,
                    width="stretch",
                    key=f"showcase_basic_{_stable_key(tool.display_name)}_v2160",
                    on_click=_open_tools,
                    args=("basic", tool.display_name, domain),
                )
                if tool.display_name == "Design and Generate Plasmid/Vector":
                    st.button(
                        "Design Plasmid",
                        width="stretch",
                        key=f"showcase_basic_{_stable_key('Design Plasmid')}_v2160",
                        on_click=_open_tools,
                        args=("basic", "Design Plasmid", domain),
                    )
    with cloning_column, st.container(border=True):
        st.markdown("### Cloning Workflow")
        st.write(
            "Choose one stage of the connected workflow for prokaryotic or eukaryotic constructs."
        )
        st.markdown("#### CDS Expression Cloning")
        for target in (
            "GOI Optimization Tool",
            "GOI Cloning Tool",
            "Final Construct Validation",
            "Suggested Cloning Primers",
            "AI Review",
        ):
            st.button(
                target,
                width="stretch",
                key=f"showcase_cloning_{_stable_key(target)}_v2160",
                on_click=_open_tools,
                args=("cloning", target),
            )
        st.markdown("#### RNA Expression Cloning")
        st.button(
            "RNA Expression Cloning",
            width="stretch",
            key=f"showcase_cloning_{_stable_key('RNA Expression Cloning')}_v2160",
            on_click=_open_tools,
            args=("cloning", "RNA Expression Cloning"),
        )
        st.button("Final Construct Validation",width="stretch",key="showcase_rna_final_validation",
            on_click=_open_tools,args=("cloning","RNA Final Construct Validation"))
        st.markdown("#### Post-application Tools")
        st.button(
            "Sequenced Construct Validation",
            width="stretch",
            key="showcase_cloning_post_v2160",
            on_click=_open_tools,
            args=("cloning", "Sequenced Construct Validation"),
        )


def _render_tutorial() -> None:
    st.markdown("## Tutorial")
    st.markdown(
        "1. Open **Tools** and choose the relevant workspace.\n"
        "2. Paste a sequence or upload an accepted file.\n"
        "3. Select scientific settings manually and run the calculation.\n"
        "4. Review warnings, evidence, methods and limitations.\n"
        "5. Download results before resetting the tool or closing the application."
    )
    st.info(
        f"CloneOne {__version__} has no Project Directory or permanent input storage. Resetting a tool clears its inputs and results."
    )


def _render_resources() -> None:
    st.markdown("# Resources")
    page = st.session_state.get("showcase_resources_page_v2162", "overview")
    views = {
        "Cloning Strategy Guide": render_cloning_strategy_guide,
        "Genome Integration Guide": render_genome_integration_guide,
        "CRISPR-Cas System Guide": render_crispr_system_guide,
    }
    if page in views:
        st.button(
            "Back to Resources",
            icon=":material/arrow_back:",
            key="resources_back_v2162",
            on_click=_set_state,
            args=("showcase_resources_page_v2162", "overview"),
        )
        views[page]()
        return
    _render_tutorial()
    st.divider()
    st.markdown("## Scientific Guides")
    st.write(
        "Choose a guide. Each opens within Resources and does not start a sequence-analysis session."
    )
    resources = (
        (
            "Cloning Strategy Guide",
            "Evidence-linked comparison of cloning strategies, constraints and validation points.",
        ),
        (
            "Genome Integration Guide",
            "Organism-aware integration concepts and validation guidance.",
        ),
        (
            "CRISPR-Cas System Guide",
            "CRISPR system selection, targeting rules and stated limitations.",
        ),
    )
    for title, description in resources:
        with st.container(border=True):
            st.markdown(f"### {title}")
            st.write(description)
            st.button(
                title,
                width="stretch",
                key=f"showcase_resource_{_stable_key(title)}_v2162",
                on_click=_set_state,
                args=("showcase_resources_page_v2162", title),
            )


def _render_contact() -> None:
    st.markdown("## Contact & Support")
    support_url = str(os.getenv("CLONEONE_SUPPORT_URL", "") or "").strip()
    support_email = str(os.getenv("CLONEONE_SUPPORT_EMAIL", SUPPORT_EMAIL) or SUPPORT_EMAIL).strip()
    if support_url.startswith(("https://", "http://")):
        st.link_button("Open official support", support_url, icon=":material/support_agent:")
    st.markdown(
        f"- General enquiries: [{CONTACT_EMAIL}](mailto:{CONTACT_EMAIL})\n"
        f"- Technical support and responsible security disclosure: "
        f"[{support_email}](mailto:{support_email})\n"
        f"- Privacy requests: [{PRIVACY_EMAIL}](mailto:{PRIVACY_EMAIL})\n"
        f"- Operator administration: [{ADMIN_EMAIL}](mailto:{ADMIN_EMAIL})"
    )
    st.caption(
        "Do not include passwords, API keys, unpublished sequences or confidential project files in a support request."
    )


def _render_faq() -> None:
    st.markdown("## FAQ")
    questions = (
        (
            "Do I have to use the tools in order?",
            "No. Each Basic Tool is independently usable; the Cloning Workflow also preserves explicit handoffs.",
        ),
        (
            "Where is Project Directory?",
            "Project Directory is disabled. CloneOne does not save uploaded files or calculated results on the server.",
        ),
        (
            "Can I install CloneOne from this page?",
            "No. This public Resources page contains the tutorial only; it does not publish application downloads or installation instructions.",
        ),
        (
            "Do I need an account?",
            "No. The public release has no login, payment or advertising system.",
        ),
        (
            "What are the upload limits?",
            "Gene/insert and plasmid/vector files are limited to 1 MB each; genome files to 25 MB; all uploads together to 30 MB per session.",
        ),
    )
    for question, answer in questions:
        st.markdown(f"### {question}")
        st.write(answer)


def _render_comments() -> None:
    st.markdown("## Comments section")
    st.write(
        "Share general feedback or a question. Comments are reviewed before publication; please do not include sequences, personal data, passwords or confidential information."
    )
    if not is_configured():
        st.info(
            "Online comments are not configured on this deployment. Please contact support by email."
        )
        return
    with st.form("cloneone_public_comment_v2161", clear_on_submit=True):
        name = st.text_input("Name", max_chars=60)
        institution = st.text_input("Institute / institution", max_chars=160)
        body = st.text_area("Comment", max_chars=1200, height=140)
        consent = st.checkbox(
            "I understand that my name, institution, approved comment and replies may be displayed publicly and stored with revision history."
        )
        submitted = st.form_submit_button("Send comment")
    if submitted:
        if not consent:
            st.error("Please confirm the publication notice before submitting.")
        else:
            try:
                enforce_session_rate_limit(
                    st.session_state,
                    "public_comment_submission",
                    limit=3,
                    window_seconds=600,
                )
                if not name.strip() or not institution.strip(): raise ValueError("Enter your name and institution.")
                submit_comment(name, body, institution=institution)
            except (CommentServiceError, RateLimitExceeded, ValueError) as exc:
                st.error(str(exc))
            else:
                st.success("Thank you. Your comment was received and is awaiting review.")
    st.markdown("## Previous Comments")
    try:
        comments = published_comments()
    except CommentServiceError:
        st.warning("Published comments are temporarily unavailable.")
        return
    if not comments:
        st.caption("No approved comments have been published yet.")
        return
    for comment in comments:
        with st.container(border=True):
            st.literal(comment.display_name + (" — " + comment.institution if comment.institution else ""))
            if comment.parent_id: st.caption("Reply to comment " + comment.parent_id[:8])
            st.literal(comment.body)
            if comment.admin_reply:
                st.markdown("**CloneOne Team**")
                st.literal(comment.admin_reply)
            with st.expander("Reply",expanded=False):
                with st.form("comment_reply_"+comment.comment_id,clear_on_submit=True):
                    reply_name=st.text_input("Name",max_chars=60,key="reply_name_"+comment.comment_id)
                    reply_institution=st.text_input("Institute / institution",max_chars=160,key="reply_institution_"+comment.comment_id)
                    reply_body=st.text_area("Reply",max_chars=1200,key="reply_body_"+comment.comment_id)
                    publish=st.checkbox("I agree to public display after moderation",key="reply_consent_"+comment.comment_id)
                    send=st.form_submit_button("Send reply")
                if send:
                    try:
                        if not publish or not reply_name.strip() or not reply_institution.strip():
                            raise ValueError("Enter your name, institution and publication agreement.")
                        enforce_session_rate_limit(st.session_state,"public_comment_submission",limit=3,window_seconds=600)
                        submit_comment(reply_name,reply_body,institution=reply_institution,parent_id=comment.comment_id)
                        st.success("Your reply was received and is awaiting review.")
                    except (CommentServiceError,RateLimitExceeded,ValueError) as exc: st.error(str(exc))


def _render_impressum() -> None:
    st.markdown("### Legal notice / Impressum")
    st.write(f"Operator: **{OPERATOR_NAME}**")
    if OPERATOR_ADDRESS:
        st.write(OPERATOR_ADDRESS)
    else:
        st.warning(
            "A legally serviceable operator address must be confirmed and added before public launch."
        )
    st.markdown(f"General contact: [{CONTACT_EMAIL}](mailto:{CONTACT_EMAIL})")
    st.markdown(f"Operator administration: [{ADMIN_EMAIL}](mailto:{ADMIN_EMAIL})")


def _render_privacy() -> None:
    st.markdown("### Privacy information")
    st.markdown(f"Privacy requests: [{PRIVACY_EMAIL}](mailto:{PRIVACY_EMAIL})")
    st.markdown(
        "- CloneOne provides no accounts, advertising, payments or operator-added analytics.\n"
        "- Uploaded files and pasted sequences are processed in the current Streamlit session.\n"
        "- CloneOne does not intentionally write user sequences or results to persistent storage.\n"
        "- Tool reset and Clear all session data remove the application's references to those values.\n"
        "- Streamlit Community Cloud may process technical connection information under its policies.\n"
        "- Do not upload identifiable human genetic, patient, clinical, confidential or proprietary data."
    )
    st.caption(
        "Closing the browser disconnects the session. Server cleanup follows the host's disconnected-session lifecycle and is not a cryptographic physical-memory erasure guarantee."
    )


def _render_terms() -> None:
    st.markdown("### Terms of use")
    st.markdown(f"General enquiries: [{CONTACT_EMAIL}](mailto:{CONTACT_EMAIL})")
    st.markdown(
        "- CloneOne is a free research application.\n"
        "- Users must have the right to process every submitted sequence.\n"
        "- The service must not be used for clinical diagnosis, patient management or regulated decisions.\n"
        "- Users must review calculations and validate experimental designs.\n"
        "- Availability is not guaranteed; hosted sessions may end."
    )


def _render_scientific_disclaimer() -> None:
    st.markdown("### Scientific disclaimer")
    st.write(
        "Exact sequence transformations are deterministic for the supplied input. ORF ranking, motif matches, primer designs, cloning plans and protein-property calculations remain in-silico results and do not establish biological function, safety, efficacy or experimental success."
    )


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
    _render_comments()
    st.divider()
    _render_faq()
    st.divider()
    _render_legal()


def render_showcase() -> None:
    _showcase_css()
    active = _render_header()
    if active == "Workspace":
        render_workspace(_open_tools, _open_workspace_guide)
    elif active == "Tools":
        _render_tools()
    elif active == "Resources":
        _render_resources()
    elif active == "Support":
        _render_support()
    else:
        _render_home()
