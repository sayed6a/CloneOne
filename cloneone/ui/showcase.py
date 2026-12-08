"""Public CloneOne showcase and unified Tools entry interface."""

from __future__ import annotations

import hashlib
import os

from cloneone.ui.i18n import st

from cloneone.ui.navigation_state import change_view, request_top
from branding import cloneone_logo_svg
from cloneone import __version__
from cloneone.deployment import clear_all_session_data
from cloneone.distribution import LICENCE_FILES, configured_downloads, shared_trial_code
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

TOP_NAVIGATION = ("Home", "Tools", "Resources", "Support")
DOWNLOAD_PLATFORMS = ("macOS", "Windows", "Linux")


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
    st.session_state.setdefault("showcase_top_nav_v2137", "Home")
    active = st.session_state.get("showcase_top_nav_v2137", "Home")
    if active not in TOP_NAVIGATION:
        active = "Home"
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
    for start in range(0, len(COURSE_TRACKS), 3):
        columns = st.columns(3, gap="medium")
        for column, course in zip(columns, COURSE_TRACKS[start : start + 3], strict=False):
            with column, st.container(border=True):
                _course_button(course)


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


def _download_button(download: dict[str, str | bool], key: str, primary: bool = True) -> None:
    if download["available"]:
        st.link_button(
            str(download["label"]),
            str(download["url"]),
            type="primary" if primary else "secondary",
            icon=":material/download:",
            width="stretch",
        )
        st.caption(str(download["artifact"]))
    else:
        st.button(
            str(download["label"]),
            icon=":material/download:",
            width="stretch",
            disabled=True,
            key=key,
        )
        st.caption("This download is not available yet.")


def _render_primer3_note() -> None:
    st.info(
        "Primer design needs Primer3, which the app does not include. "
        "The primer tools explain how to install it."
    )


def _render_mac_download(download: dict[str, str | bool]) -> None:
    st.markdown("### CloneOne for macOS")
    st.caption("Needs a Mac with Apple silicon (M1 or later) and macOS 13 Ventura or later.")
    _download_button(download, "home_download_mac")
    st.markdown(
        "1. Download the file and open it. Your Mac unzips it to **CloneOne.app**.\n"
        "2. Drag **CloneOne.app** into your **Applications** folder.\n"
        "3. Open CloneOne. The first time, macOS stops it because the app is not yet notarised "
        "by Apple. Close the message, open **System Settings ▸ Privacy & Security**, scroll down "
        "and choose **Open Anyway** next to CloneOne. This is needed only once.\n"
        "4. When CloneOne asks for a trial key, type the trial code shown below.\n"
        "5. Your work is saved in the folder **Documents ▸ CloneOne Library**. You can choose "
        "another folder in **CloneOne ▸ Settings**."
    )
    _render_primer3_note()


def _render_windows_download(
    installer: dict[str, str | bool], portable: dict[str, str | bool]
) -> None:
    st.markdown("### CloneOne for Windows")
    st.caption("Needs Windows 10 or 11 (64-bit). No administrator rights are needed.")
    _download_button(installer, "home_download_windows")
    st.markdown(
        "1. Download the installer and open it.\n"
        "2. If Windows says **Windows protected your PC**, the program is not yet code-signed. "
        "Choose **More info**, then **Run anyway**.\n"
        "3. Follow the installer. It installs CloneOne for your user and adds it to the Start menu.\n"
        "4. Open CloneOne from the Start menu. When it asks for a trial key, type the trial code "
        "shown below.\n"
        "5. Your work is saved in the folder **Documents\\CloneOne Library**. You can choose "
        "another folder in the app's Settings."
    )
    _render_primer3_note()
    if portable["available"]:
        st.markdown("#### Portable copy")
        st.write("Unzip it anywhere and run **CloneOne.exe**. Nothing is installed.")
        _download_button(portable, "home_download_windows_portable", primary=False)


def _render_trial_code() -> None:
    st.markdown("### Trial code")
    trial = shared_trial_code()
    if trial is None:
        st.info(
            "The trial code will be shown here when the downloads open. "
            f"Until then, ask for one at {CONTACT_EMAIL}."
        )
        return
    st.write("CloneOne asks for a trial key the first time it opens. Type this code:")
    st.code(trial.code, language=None)
    st.caption(
        f"Each computer can use CloneOne for {trial.days} days from the day the code is first "
        f"entered. New installations must enter it by {trial.activate_by.isoformat()}."
    )


def _render_licence() -> None:
    st.markdown("### Licence")
    st.write(
        "CloneOne is proprietary software. Installing or using the app means accepting the "
        "CloneOne Licence below. The app also contains third-party software that keeps its own "
        "licences; these texts are inside the app as well."
    )
    with st.expander("Licences and third-party notices"):
        for licence in LICENCE_FILES:
            st.download_button(
                licence.label,
                data=licence.path.read_bytes(),
                file_name=licence.file_name,
                mime="text/plain",
                width="stretch",
                key=f"home_licence_{_stable_key(licence.file_name)}",
            )


def _render_downloads() -> None:
    st.markdown("## Download CloneOne")
    st.write(
        "The desktop app keeps your sequences, tool results and their history in a library "
        "folder on your own computer. Every tool runs on your computer and sends nothing off it."
    )
    st.session_state.setdefault("home_download_platform", DOWNLOAD_PLATFORMS[0])
    platform = st.segmented_control(
        "Choose your computer",
        DOWNLOAD_PLATFORMS,
        key="home_download_platform",
        width="stretch",
    )
    if platform not in DOWNLOAD_PLATFORMS:
        st.caption("Choose macOS, Windows or Linux to see how to download CloneOne.")
        return
    downloads = configured_downloads()
    with st.container(border=True):
        if platform == "macOS":
            _render_mac_download(downloads["mac"])
        elif platform == "Windows":
            _render_windows_download(downloads["windows"], downloads["windows-portable"])
        else:
            st.markdown("### CloneOne for Linux")
            st.info(
                "CloneOne for Linux is coming soon. Until it is ready, every CloneOne tool "
                "works in your browser under **Tools**."
            )
            return
    _render_trial_code()
    _render_licence()


def _render_home() -> None:
    st.markdown(
        '<div class="cloneone-section-kicker">Molecular cloning and sequence design</div>',
        unsafe_allow_html=True,
    )
    st.markdown("# CloneOne")
    st.write(
        "CloneOne is a focused workbench for molecular cloning and sequence analysis. It keeps "
        "sequence changes, method settings, predicted results and outputs visible across one "
        "connected workflow. Use it free in your browser under **Tools**. "
        "No login, subscription, payment or advertising is required. "
        "You can also download the desktop app to keep your work in a library on your own computer."
    )
    st.markdown("### What CloneOne provides")
    st.markdown(
        "- GOI preparation and expression-oriented sequence design.\n"
        "- Restriction cloning, Gibson Assembly, Golden Gate and recombination planning.\n"
        "- Final-construct review, annotation, maps and primer design.\n"
        "- Sequence operations, ORF analysis, translation, mapping, CRISPR planning and "
        "scientific guides."
    )
    st.caption(
        "CloneOne produces in-silico results that need experimental review and validation. "
        "It is not a diagnostic or clinical system."
    )
    st.divider()
    _render_tutorial()
    st.divider()
    _render_downloads()


def _render_resources() -> None:
    st.markdown("# Resources")
    page = st.session_state.get("showcase_resources_page_v2162", "overview")
    views = {
        "Cloning Strategy Guide": render_cloning_strategy_guide,
        "Genome Integration Guide": render_genome_integration_guide,
        "CRISPR-Cas System Guide": render_crispr_system_guide,
    }
    selected_course = st.session_state.get("showcase_course_v2150")
    if selected_course in {course.course_id for course in COURSE_TRACKS}:
        st.button(
            "Back to Resources",
            icon=":material/arrow_back:",
            key="learning_back_v2162",
            on_click=_set_state,
            args=("showcase_course_v2150", ""),
        )
        _render_course_detail(selected_course)
        return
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
    st.divider()
    _render_learning()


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
            "Can I install CloneOne on my computer?",
            "Yes. Home ▸ Download CloneOne has the macOS and Windows apps, the steps to install them and the trial code. A Linux version is coming soon.",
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
    if active == "Tools":
        _render_tools()
    elif active == "Resources":
        _render_resources()
    elif active == "Support":
        _render_support()
    else:
        _render_home()
