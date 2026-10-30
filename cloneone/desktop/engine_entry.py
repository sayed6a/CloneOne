"""Run the tool engine: ``python -m cloneone.desktop.engine_entry`` or ``CloneOne --engine``.

The engine stops by itself when the CloneOne window process that started it is
gone, so a crash of the app never leaves a server running.
"""

from __future__ import annotations

import os
import sys
import threading
import time

from cloneone.desktop.engine import APPLICATION, ENV_PARENT_PID


def _exit_when_parent_dies(parent_pid: int, interval: float = 1.0) -> None:
    def watch() -> None:
        while True:
            if os.getppid() != parent_pid:
                os._exit(0)
            time.sleep(interval)

    threading.Thread(target=watch, name="cloneone-parent-watch", daemon=True).start()


def run_engine(args: list[str]) -> int:
    parent = os.environ.get(ENV_PARENT_PID, "")
    if parent.isdigit():
        _exit_when_parent_dies(int(parent))
    from streamlit.web import cli

    sys.argv = ["streamlit", "run", str(APPLICATION), *args]
    try:
        cli.main()
    except SystemExit as exit_request:
        return int(exit_request.code or 0)
    return 0


if __name__ == "__main__":
    sys.exit(run_engine(sys.argv[1:]))
