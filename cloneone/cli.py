"""Starting CloneOne, and asking an operator's questions about it.

This is a **launcher and operator tool**, not a scientific command line. It
starts the web application, prints an environment report, validates deployment
settings, summarises a downloaded log and emits the public page manifest. It
computes no sequence, calls no scientific service, and produces no result a
paper could cite.

That is worth saying plainly because the opposite is easy to assume. A
``cloneone`` entry point on the PATH looks like somewhere to pipe a FASTA file,
and an audit of this project began from the expectation that web, desktop and
CLI each offer the science and should be compared against one another. Two of
those three exist; this is not the third. The comparison that does matter --
the web application against the native Mac application, on the thirteen tools
both carry -- lives in ``tests/desktop/test_tool_parity_*.py``.

``tests/test_cli.py`` holds this claim to a test: nothing here may import
``cloneone.services`` or a scientific module. If this file ever does acquire a
scientific subcommand, that test fails and this docstring has to be rewritten
rather than quietly left standing.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

from cloneone import __version__
from cloneone.operations import (
    deployment_readiness,
    format_deployment_readiness,
    summarize_security_log,
)
from cloneone.platform.capabilities import capability_report
from cloneone.preflight import ensure_cloneone_ready, environment_report, format_environment_report
from cloneone.web_metadata import public_web_manifest


def workbench_path() -> Path:
    """Return the packaged Streamlit application entry point."""
    return Path(__file__).resolve().parent / "ui" / "application.py"


def streamlit_command(*, no_browser: bool = False, port: int | None = None) -> list[str]:
    """Build the command used to launch the CloneOne Streamlit UI."""
    command = [sys.executable, "-m", "streamlit", "run", str(workbench_path())]
    if no_browser:
        command.extend(["--server.headless", "true"])
    if port is not None:
        command.extend(["--server.port", str(port)])
    return command


def doctor_report() -> dict:
    """Return a troubleshooting report with runtime and dependency smoke tests."""
    report = capability_report()
    report.update(environment_report())
    # Backward-compatible package-presence summary retained for existing callers/tests.
    report["python_packages"] = {
        name: bool(info.get("present")) for name, info in report.get("packages", {}).items()
    }
    report.update(
        {
            "cloneone_version": __version__,
            "workbench": str(workbench_path()),
            "workbench_exists": workbench_path().is_file(),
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
        "--deployment-check",
        action="store_true",
        help="validate deployment settings without printing secret values, then exit",
    )
    parser.add_argument(
        "--summarize-security-log",
        metavar="PATH",
        help="print privacy-safe aggregate counts from a downloaded CloneOne log",
    )
    parser.add_argument(
        "--web-manifest",
        action="store_true",
        help="print the public direct-tool and canonical-page manifest as JSON, then exit",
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
        report = doctor_report()
        print(format_environment_report(report))
        return
    if args.deployment_check:
        report = deployment_readiness()
        print(format_deployment_readiness(report), end="")
        if not report["ready"]:
            raise SystemExit(2)
        return
    if args.summarize_security_log:
        try:
            summary = summarize_security_log(args.summarize_security_log)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        print(json.dumps(summary, indent=2, sort_keys=True))
        return
    if args.web_manifest:
        print(json.dumps(public_web_manifest(), indent=2, sort_keys=True))
        return

    ensure_cloneone_ready()

    workbench = workbench_path()
    if not workbench.is_file():
        raise SystemExit(f"CloneOne workbench not found: {workbench}")
    if importlib.util.find_spec("streamlit") is None:
        raise SystemExit(
            "Streamlit is not installed in the active Python environment. "
            "Install CloneOne with 'python -m pip install -e .'."
        )

    raise SystemExit(subprocess.call(streamlit_command(no_browser=args.no_browser, port=args.port)))


if __name__ == "__main__":
    main()
