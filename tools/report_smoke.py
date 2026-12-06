"""Turn a smoke-test report into GitHub annotations, and fail when a step failed.

    python tools/report_smoke.py <folder holding smoke-report.json>

Annotations are shown on the run page and can be read through the API without
signing in, so someone who cannot open the log can still see each step and a
small copy of every screenshot (a JPEG written out as base64 text).
"""

from __future__ import annotations

import base64
import io
import json
import sys
from pathlib import Path

THUMBNAIL_WIDTH = 640
MAX_ANNOTATION_BYTES = 60_000  # GitHub keeps annotation messages under 64 KB


def escape(text: str) -> str:
    return text.replace("%", "%25").replace("\r", "").replace("\n", "%0A")


def annotation(level: str, title: str, message: str) -> str:
    return f"::{level} title={escape(title)}::{escape(message)}"


def thumbnail_base64(path: Path, width: int = THUMBNAIL_WIDTH) -> str:
    """A small JPEG of the screenshot as base64, made smaller until it fits."""
    from PIL import Image

    with Image.open(path) as image:
        picture = image.convert("RGB")
    for target, quality in ((width, 60), (width * 3 // 4, 50), (width // 2, 45)):
        copy = picture.copy()
        copy.thumbnail((target, target * 4))
        buffer = io.BytesIO()
        copy.save(buffer, format="JPEG", quality=quality, optimize=True)
        text = base64.b64encode(buffer.getvalue()).decode("ascii")
        if len(text) < MAX_ANNOTATION_BYTES:
            return text
    return ""


def report_lines(folder: Path) -> tuple[list[str], bool]:
    report = folder / "smoke-report.json"
    if not report.is_file():
        exit_note = folder / "exit.txt"
        why = exit_note.read_text(encoding="utf-8").strip() if exit_note.is_file() else ""
        return [annotation("error", "Smoke test", f"no report was written. {why}")], False
    data = json.loads(report.read_text(encoding="utf-8"))
    steps = data.get("steps", [])
    lines = []
    summary = [
        f"{'PASS' if step['passed'] else 'FAIL'} {step['name']} ({step['seconds']:.1f} s): "
        f"{step['detail']}"
        for step in steps
    ]
    lines.append(annotation("notice", "Smoke test steps", "\n".join(summary)))
    for step in steps:
        if not step["passed"]:
            lines.append(annotation("error", f"Smoke test failed: {step['name']}", step["detail"]))
    for name in data.get("screenshots", []):
        encoded = thumbnail_base64(folder / name)
        if encoded:
            lines.append(
                annotation("notice", f"Screenshot {name}", f"data:image/jpeg;base64,{encoded}")
            )
    passed = bool(steps) and all(step["passed"] for step in steps)
    return lines, passed


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    lines, passed = report_lines(Path(args[0]))
    print("\n".join(lines))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
