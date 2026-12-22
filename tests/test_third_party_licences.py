"""The Primer3 licence position, held to the installed package rather than to prose.

`THIRD_PARTY_NOTICES.md` claims Primer3 is GPL-2.0-or-later and that the Windows
app may therefore bundle it alongside GPL-3.0-or-later CloneOne. The claim is
true, but the evidence for it is easy to get wrong: the `LICENSE` file in the
wheel is the plain text of GPL v2, whose appendix ("How to Apply These Terms to
Your New Programs") contains the words "or (at your option) any later version"
as a template for projects to copy. Every GPL v2 copy carries that appendix, so
reading it as Primer3's own election proves nothing. CloneOne's audit made that
mistake once.

These tests read the grant where it actually is -- the authors' notices in the
source files -- so the notice document is checked against the package instead of
against itself.
"""

from __future__ import annotations

import importlib.util
import re
from importlib import metadata
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
NOTICES = ROOT / "THIRD_PARTY_NOTICES.md"

# The words that matter, with runs of whitespace left open: the notices wrap
# across lines and across comment markers, differently in C and in Python.
OR_LATER = re.compile(
    r"either\s+version\s+2\s+of\s+the\s+License,\s+or\s+\(at\s+your\s+option\)\s+"
    r"any\s+later\s+version",
    re.IGNORECASE,
)


def _primer3_dir() -> Path:
    spec = importlib.util.find_spec("primer3")
    if spec is None or spec.origin is None:
        pytest.skip("primer3-py is not installed; it is an optional extra on Mac")
    return Path(spec.origin).parent


def _text(path: Path) -> str:
    """The file as text, with any stray bytes dropped: these are C sources."""
    return path.read_text(encoding="utf-8", errors="replace")


def _unwrapped(text: str) -> str:
    """Comment markers and line breaks removed, so a wrapped grant reads as one line."""
    return re.sub(r"[\r\n]+[ \t]*[#*]?[ \t]*", " ", text)


def test_the_notices_name_the_version_whose_licence_was_read():
    """A later primer3-py must be re-read, not assumed to grant the same terms."""
    _primer3_dir()
    installed = metadata.version("primer3-py")
    notices = NOTICES.read_text(encoding="utf-8")
    assert f"primer3-py {installed}" in notices, (
        f"THIRD_PARTY_NOTICES.md records the licence as read in some other version, "
        f"but primer3-py {installed} is installed. Re-read the source notices in "
        f"the installed package and update the section, including its file counts."
    )


def test_the_bundled_primer3_c_core_grants_version_2_or_later():
    """Upstream Primer3's own notice, which is what the Windows app distributes."""
    core = _primer3_dir() / "src" / "libprimer3" / "libprimer3.c"
    assert core.is_file(), f"the bundled Primer3 C core is not at {core}"
    body = _unwrapped(_text(core))
    assert OR_LATER.search(body), (
        "libprimer3.c no longer carries the version-2-or-later grant. The Windows "
        "bundle's right to distribute Primer3 under GPL v3 rests on it."
    )
    # The grant is upstream Primer3's, not only the bindings authors'.
    assert "Whitehead Institute" in body
    assert "primer3 suite and libraries are free software" in body


def test_the_primer3_bindings_grant_version_2_or_later():
    """primer3-py's own notice, the other layer the app distributes."""
    body = _unwrapped(_text(_primer3_dir() / "__init__.py"))
    assert OR_LATER.search(body), (
        "primer3/__init__.py no longer carries the version-2-or-later grant."
    )
    assert "Ben Pruitt" in body


def test_the_grant_reaches_the_whole_package_not_one_file():
    """Both layers, across their source, rather than a single header."""
    package = _primer3_dir()
    carriers = [
        path
        for path in sorted(package.rglob("*"))
        if path.is_file()
        and path.suffix in {".c", ".h", ".py", ".pyx", ".pxd", ".pxi", ".txt"}
        and OR_LATER.search(_unwrapped(_text(path)))
    ]
    suffixes = {path.suffix for path in carriers}
    assert ".c" in suffixes and ".h" in suffixes, (
        "the C core no longer carries the grant in its own sources"
    )
    assert ".py" in suffixes, "the Python bindings no longer carry the grant"
    assert len(carriers) > 30, (
        f"only {len(carriers)} files carry the grant; the notices describe forty-two. "
        f"Re-read the package and correct the count."
    )


def test_the_packaging_metadata_still_says_v2_only():
    """The scanner mismatch the notices warn about is real, and still current.

    If upstream ever corrects its metadata to or-later, the warning becomes
    stale and should be removed rather than left to mislead.
    """
    _primer3_dir()
    meta = metadata.metadata("primer3-py")
    declared = meta.get("License") or ""
    classifiers = meta.get_all("Classifier") or []
    licence_classifiers = [c for c in classifiers if c.startswith("License ::")]
    says_v2_only = "GPLv2" in declared or any(
        "General Public License v2 (GPLv2)" in c for c in licence_classifiers
    )
    assert says_v2_only, (
        "primer3-py's packaging metadata no longer declares GPLv2-only. "
        "THIRD_PARTY_NOTICES.md warns that scanners will read v2-only from it; "
        "if that is fixed upstream, drop the warning."
    )


def test_the_notices_warn_against_citing_the_licence_appendix():
    """The trap that was fallen into once is written down, so it is not fallen into again."""
    notices = NOTICES.read_text(encoding="utf-8")
    assert "How to Apply These Terms to Your New Programs" in notices, (
        "THIRD_PARTY_NOTICES.md should say why the wheel's LICENSE file is not the "
        "evidence: the or-later words in it belong to the GPL v2 appendix template."
    )
    assert "libprimer3.c" in notices, (
        "THIRD_PARTY_NOTICES.md should cite the source file the grant was read from."
    )
