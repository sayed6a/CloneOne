"""Consolidated Project Directory interface and shared project-state helpers."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import streamlit as st

from project_repository import (
    create_project,
    default_workspace_root,
    ensure_workspace,
    list_files,
    list_projects,
)

WORKSPACE_KEY = "cloneone_workspace_root_v212"
ACTIVE_PROJECT_KEY = "active_project_name_v212"
LEGACY_PROJECT_KEY = "project_name"
NOTICE_KEY = "project_notice_v2137"


def clear_project_identity() -> None:
    st.session_state[ACTIVE_PROJECT_KEY] = ""
    st.session_state.pop(LEGACY_PROJECT_KEY, None)


def workspace_root() -> Path:
    raw = st.session_state.get(WORKSPACE_KEY, str(default_workspace_root()))
    try:
        root = ensure_workspace(raw)
    except Exception:  # noqa: BLE001 - recover from invalid or unavailable workspace paths.
        root = ensure_workspace(default_workspace_root())
        st.session_state[WORKSPACE_KEY] = str(root)
        clear_project_identity()
    return root


def available_projects():
    try:
        return list_projects(workspace_root())
    except Exception:  # noqa: BLE001 - a workspace listing failure must not crash the UI.
        return []


def active_project_name() -> str:
    """Return only an explicitly selected project; never auto-select one."""
    names = [project.name for project in available_projects()]
    current = str(st.session_state.get(ACTIVE_PROJECT_KEY, "") or "")
    if current not in names:
        clear_project_identity()
        return ""
    st.session_state[LEGACY_PROJECT_KEY] = current
    return current


def change_workspace(path: str | Path) -> Path:
    """Change workspace and clear all stale project identity."""
    root = ensure_workspace(path)
    st.session_state[WORKSPACE_KEY] = str(root)
    clear_project_identity()
    return root


def _set_active_project(project_name: str) -> None:
    st.session_state[ACTIVE_PROJECT_KEY] = project_name
    st.session_state[LEGACY_PROJECT_KEY] = project_name


def _saved_project_rows(projects) -> list[dict[str, object]]:
    return [
        {
            "Project directory": project.name,
            "Files": len(list_files(workspace_root(), project.name, None, fasta_only=False)),
            "Stored path": str(project.path),
        }
        for project in projects
    ]


def render_project_directory() -> None:
    """Render project creation, selection and saved directories in one panel."""
    st.subheader("Project Directory")
    notice = st.session_state.pop(NOTICE_KEY, None)
    if notice:
        (st.success if notice[0] == "success" else st.error)(notice[1])

    with st.container(border=True):
        st.markdown("### Description")
        st.write(
            "A CloneOne workspace is the parent location that contains saved project directories. "
            "Create a new project or explicitly select an existing project before using project-based "
            "inputs and saves. CloneOne never selects a previous project automatically."
        )

        st.divider()
        st.markdown("### Create New Project Directory")
        st.caption("Choose the workspace location for the new project, then give it a short name.")
        create_workspace = st.text_input(
            "Workspace location for new project",
            value=str(workspace_root()),
            key="project_create_workspace_v2137",
            help="This parent workspace is editable when creating a new project.",
        )
        new_project = st.text_input(
            "Project name",
            key="new_project_name_v2137",
            placeholder="e.g. fliC_clone",
            max_chars=15,
            help="Maximum 15 characters.",
        )
        if st.button(
            "Create project directory",
            type="primary",
            use_container_width=True,
            key="create_project_v2137",
        ):
            try:
                requested_root = ensure_workspace(create_workspace)
                if requested_root != workspace_root():
                    change_workspace(requested_root)
                info = create_project(requested_root, new_project)
                _set_active_project(info.name)
                st.session_state[NOTICE_KEY] = (
                    "success",
                    f"Project directory created and selected: {info.name}",
                )
                st.rerun()
            except Exception as exc:  # noqa: BLE001 - show validated repository errors in the UI.
                st.error(str(exc))

        st.divider()
        st.markdown("### Select Existing Project Directory")
        st.caption(
            "Select a saved project from the active workspace. Its stored path is read-only here."
        )
        projects = available_projects()
        names = [project.name for project in projects]
        placeholder = "— Select a project directory —"
        if not names:
            st.info("No CloneOne project directories were found in this workspace.")
        else:
            selected = st.selectbox(
                "Saved project directory",
                [placeholder] + names,
                index=0,
                key="project_directory_selector_v2137",
            )
            selected_info = next((item for item in projects if item.name == selected), None)
            if selected_info:
                st.code(str(selected_info.path), language=None)
            use_col, clear_col = st.columns(2)
            if use_col.button(
                "Use selected directory",
                type="primary",
                use_container_width=True,
                disabled=selected == placeholder,
                key="activate_project_directory_v2137",
            ):
                _set_active_project(selected)
                st.session_state[NOTICE_KEY] = (
                    "success",
                    f"Active project directory: {selected}",
                )
                st.rerun()
            if clear_col.button(
                "Clear active directory",
                use_container_width=True,
                disabled=not bool(active_project_name()),
                key="clear_project_directory_v2137",
            ):
                clear_project_identity()
                st.session_state[NOTICE_KEY] = (
                    "success",
                    "Active project directory cleared.",
                )
                st.rerun()

        st.divider()
        st.markdown("### Saved Project Directories")
        if not projects:
            st.caption("No saved CloneOne project directories are available in this workspace.")
        else:
            st.dataframe(
                pd.DataFrame(_saved_project_rows(projects)),
                use_container_width=True,
                hide_index=True,
            )

    active_name = active_project_name()
    st.markdown("### Active project directory")
    if active_name:
        active_path = workspace_root() / active_name
        st.code(str(active_path), language=None)
        files = list_files(workspace_root(), active_name, None, fasta_only=False)
        st.caption(f"{len(files)} saved file(s) in this project directory.")
    else:
        st.info("No active project directory is selected.")

    st.markdown("### Active workspace")
    st.code(str(workspace_root()), language=None)
    with st.expander("Change active workspace", expanded=False):
        st.caption("Changing the workspace clears the active project to prevent stale state.")
        new_root = st.text_input(
            "New workspace directory",
            value=str(workspace_root()),
            key="project_change_workspace_v2137",
        )
        if st.button(
            "Change workspace",
            use_container_width=True,
            key="project_change_workspace_button_v2137",
        ):
            try:
                root = change_workspace(new_root)
                st.session_state[NOTICE_KEY] = (
                    "success",
                    f"Workspace selected: {root}. Select a project directory explicitly.",
                )
                st.rerun()
            except Exception as exc:  # noqa: BLE001 - show workspace/path errors in the UI.
                st.error(f"Could not use this workspace: {exc}")
