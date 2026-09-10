"""Direct-route adapter for the existing GOI Optimization workflow.

This module deliberately contains no codon-optimization calculation. It opens
the established cloning workbench at its GOI Optimization stage so direct and
workflow entry use the same widgets, session keys, service and exports.
"""

from __future__ import annotations

import runpy
from pathlib import Path

from cloneone.ui.i18n import st

GOI_OPTIMIZATION_TAB = "GOI Optimization Tool"


def render_goi_optimization_tool() -> None:
    st.session_state.setdefault("workflow_tabs", GOI_OPTIMIZATION_TAB)
    workbench = Path(__file__).resolve().with_name("workbench.py")
    runpy.run_path(
        str(workbench),
        init_globals={
            "CLONEONE_EMBEDDED_SHELL": True,
            "CLONEONE_DIRECT_TOOL_ROUTE": True,
        },
        run_name="__main__",
    )
