"""Record and check SHA-256 digests for the files a release hands out.

CloneOne's desktop builds are not code-signed, so somebody who downloads one
has no signature to check it against. A digest is the weaker thing that is
available, and it is worth being exact about what it does:

* It shows a download arrived whole. A truncated or corrupted copy fails.
* It lets a file served from somewhere other than GitHub be compared against
  what the build actually produced, because the build writes its digests into
  the workflow run summary, which belongs to the run and not to the file host.

It does **not** establish who made the file. A digest published beside the file
it describes is only as trustworthy as whoever published both, so anyone able
to replace the download can replace the list next to it. That is why the run
summary matters: it is the copy the file host does not control.

Usage::

    python tools/checksums.py write dist/windows/SHA256SUMS.txt FILE [FILE ...]
    python tools/checksums.py check dist/windows/SHA256SUMS.txt
    python tools/checksums.py summary dist/windows/SHA256SUMS.txt

``write`` records bare file names, so ``sha256sum -c SHA256SUMS.txt`` works
when run in the directory holding them. ``summary`` prints a Markdown table for
a GitHub Actions step summary.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

CHUNK = 1 << 20
SUMS_NAME = "SHA256SUMS.txt"


def digest(path: Path) -> str:
    """The SHA-256 of a file, read in chunks so a large build does not load."""

    hasher = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(CHUNK), b""):
            hasher.update(block)
    return hasher.hexdigest()


def format_sums(paths: list[Path]) -> str:
    """The ``sha256sum`` format: digest, two spaces, bare name, sorted."""

    lines = sorted(f"{digest(path)}  {path.name}" for path in paths)
    return "\n".join(lines) + "\n"


def write_sums(output: Path, paths: list[Path]) -> Path:
    names = [path.name for path in paths]
    duplicates = sorted({name for name in names if names.count(name) > 1})
    if duplicates:
        raise SystemExit(
            f"Two files share a name, so the list would be ambiguous: {', '.join(duplicates)}"
        )
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        raise SystemExit(f"Not a file: {', '.join(missing)}")
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(format_sums(paths), encoding="utf-8")
    return output


def read_sums(path: Path) -> dict[str, str]:
    recorded: dict[str, str] = {}
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        head, separator, name = line.partition("  ")
        if not separator or len(head) != 64 or not all(c in "0123456789abcdef" for c in head):
            raise SystemExit(f"{path}:{number}: not a sha256sum line: {line!r}")
        recorded[name.lstrip("*")] = head
    if not recorded:
        raise SystemExit(f"{path} records no digests")
    return recorded


def check_sums(path: Path) -> list[str]:
    """Every file in the list, re-hashed. Returns the problems, in order."""

    problems = []
    for name, expected in sorted(read_sums(path).items()):
        target = path.parent / name
        if not target.is_file():
            problems.append(f"{name}: recorded but missing")
            continue
        actual = digest(target)
        if actual != expected:
            problems.append(f"{name}: expected {expected}, found {actual}")
    return problems


def summary_table(path: Path) -> str:
    rows = "\n".join(
        f"| `{name}` | `{value}` |" for name, value in sorted(read_sums(path).items())
    )
    return (
        "### SHA-256 of the files this run built\n\n"
        "Compare these with the file you downloaded before you run it. They show "
        "the download arrived whole and matches this build; they do not say who "
        "built it, and these programs are not code-signed. "
        "`SECURITY.md` has the commands.\n\n"
        "| File | SHA-256 |\n| --- | --- |\n" + rows + "\n"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = parser.add_subparsers(dest="command", required=True)

    writer = sub.add_parser("write", help="record digests for FILES")
    writer.add_argument("output", type=Path)
    writer.add_argument("files", type=Path, nargs="+")

    checker = sub.add_parser("check", help="re-hash every file in the list")
    checker.add_argument("sums", type=Path)

    printer = sub.add_parser("summary", help="print a Markdown table of the list")
    printer.add_argument("sums", type=Path)

    args = parser.parse_args(argv)
    if args.command == "write":
        written = write_sums(args.output, args.files)
        print(written.read_text(encoding="utf-8"), end="")
        print(f"Wrote {written}", file=sys.stderr)
        return 0
    if args.command == "summary":
        print(summary_table(args.sums), end="")
        return 0

    problems = check_sums(args.sums)
    for problem in problems:
        print(problem, file=sys.stderr)
    if problems:
        print(f"{len(problems)} file(s) do not match {args.sums}", file=sys.stderr)
        return 1
    print(f"Every file in {args.sums} matches.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
