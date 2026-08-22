from __future__ import annotations

import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

from cloneone import __version__
from cloneone.platform.capabilities import capability_report


def workbench_path() -> Path:
    """Return the packaged Streamlit workbench path."""
    return Path(__file__).resolve().parent / "ui" / "workbench.py"


def streamlit_command(*, no_browser: bool = False, port: int | None = None) -> list[str]:
    """Build the command used to launch the CloneOne Streamlit UI."""
    command = [sys.executable, "-m", "streamlit", "run", str(workbench_path())]
    if no_browser:
        command.extend(["--server.headless", "true"])
    if port is not None:
        command.extend(["--server.port", str(port)])
    return command


def doctor_report() -> dict:
    """Return a lightweight environment report for installation troubleshooting."""
    report = capability_report()
    report.update(
        {
            "cloneone_version": __version__,
            "workbench": str(workbench_path()),
            "workbench_exists": workbench_path().is_file(),
            "python_packages": {
                package: importlib.util.find_spec(module) is not None
                for package, module in {
                    "streamlit": "streamlit",
                    "biopython": "Bio",
                    "pandas": "pandas",
                    "primer3-py": "primer3",
                    "reportlab": "reportlab",
                }.items()
            },
        }
    )
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cloneone",
        description="CloneOne molecular sequence design, cloning and verification workspace.",
    )
    parser.add_argument("--version", action="version", version=f"CloneOne {__version__}")
    parser.add_argument(
        "--doctor",
        action="store_true",
        help="print a cross-platform environment and dependency report, then exit",
    )
    parser.add_argument(
        "--no-browser",
        action="store_true",
        help="launch Streamlit in headless mode without opening a browser",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=None,
        help="launch Streamlit on a specific local port",
    )
    return parser


def main(argv: list[str] | None = None) -> None:
    args = _parser().parse_args(argv)

    if args.doctor:
        print(json.dumps(doctor_report(), indent=2))
        return

    workbench = workbench_path()
    if not workbench.is_file():
        raise SystemExit(f"CloneOne workbench not found: {workbench}")
    if importlib.util.find_spec("streamlit") is None:
        raise SystemExit(
            "Streamlit is not installed in the active Python environment. "
            "Install CloneOne with 'python -m pip install -e .'."
        )

    raise SystemExit(
        subprocess.call(streamlit_command(no_browser=args.no_browser, port=args.port))
    )


if __name__ == "__main__":
    main()
