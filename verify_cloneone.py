#!/usr/bin/env python3
"""Print an environment report, and optionally write it to a chosen directory.

Run with no arguments it only prints. Until the audit of 31 December 2026 it
also dropped ``CloneOne_environment_report.txt`` and ``.json`` into whatever
directory it happened to be started from, which for a user following the README
is their home folder or a clone they did not expect to have files added to.
Writing is now something the caller asks for and chooses a place for.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from cloneone.preflight import environment_report, format_environment_report

TEXT_NAME = "CloneOne_environment_report.txt"
JSON_NAME = "CloneOne_environment_report.json"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "-o",
        "--output-dir",
        type=Path,
        help=(
            "directory to write "
            f"{TEXT_NAME} and {JSON_NAME} into; "
            "omit to print the report and write nothing"
        ),
    )
    args = parser.parse_args(argv)

    report = environment_report()
    print(format_environment_report(report))

    if args.output_dir is None:
        return

    destination = args.output_dir.expanduser().resolve()
    destination.mkdir(parents=True, exist_ok=True)
    text_path = destination / TEXT_NAME
    json_path = destination / JSON_NAME
    text_path.write_text(format_environment_report(report), encoding="utf-8")
    json_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"\nWrote {text_path}\nWrote {json_path}")


if __name__ == "__main__":
    main()
