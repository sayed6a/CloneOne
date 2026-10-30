"""Run the tool engine inside the bundled CloneOne.app (``CloneOne --engine ...``)."""

from __future__ import annotations

import sys

from cloneone.desktop.engine import APPLICATION


def run_engine(args: list[str]) -> int:
    from streamlit.web import cli

    sys.argv = ["streamlit", "run", str(APPLICATION), *args]
    try:
        cli.main()
    except SystemExit as exit_request:
        return int(exit_request.code or 0)
    return 0
