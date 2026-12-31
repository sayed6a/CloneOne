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


def _notices() -> str:
    """The notices with runs of whitespace flattened to single spaces.

    Every check here looks for a phrase, and the notices are wrapped prose: a
    phrase that reads as one line in the file may be split across two. Asserting
    on the raw text makes a test that passes or fails on where a paragraph
    happens to wrap, which caught this file out once already.
    """
    return re.sub(r"\s+", " ", NOTICES.read_text(encoding="utf-8"))


def test_the_notices_name_the_version_whose_licence_was_read():
    """A later primer3-py must be re-read, not assumed to grant the same terms."""
    _primer3_dir()
    installed = metadata.version("primer3-py")
    notices = _notices()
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


def test_the_notices_describe_the_metadata_the_installed_package_actually_has():
    """The scanner warning has to match the installed wheel, either way round.

    This test used to assert that the metadata *still* said GPLv2-only, and
    said in its own docstring that the warning should be dropped if upstream
    ever corrected it. Upstream did: 2.3.0 declared `License: GPLv2`, and 2.4.0
    declares `GPL-2.0-or-later` with the matching `GPLv2+` classifier. The old
    test then failed on a true statement about the world, which is the wrong
    shape for a guard -- it asserted one version's accident rather than the
    agreement between the notices and the package.

    So it now reads the installed metadata and requires the notices to describe
    *that*. Both states are documented, so this passes on 2.3.0 and on 2.4.0
    and fails if a future version changes the position again without the
    notices following.
    """
    _primer3_dir()
    installed = metadata.version("primer3-py")
    meta = metadata.metadata("primer3-py")
    declared = meta.get("License") or ""
    classifiers = meta.get_all("Classifier") or []
    licence_classifiers = [c for c in classifiers if c.startswith("License ::")]

    says_v2_only = "GPLv2" in declared or any(
        "General Public License v2 (GPLv2)" in c for c in licence_classifiers
    )
    says_or_later = "or-later" in declared or any(
        "v2 or later (GPLv2+)" in c for c in licence_classifiers
    )
    assert says_v2_only != says_or_later, (
        f"primer3-py {installed} metadata is neither clearly v2-only nor clearly "
        f"or-later (License: {declared!r}, classifiers: {licence_classifiers}). "
        f"Read it and say which in THIRD_PARTY_NOTICES.md."
    )

    notices = _notices()
    if says_or_later:
        assert "`License: GPL-2.0-or-later`" in notices, (
            f"primer3-py {installed} declares or-later in its metadata, which "
            f"agrees with its source, but THIRD_PARTY_NOTICES.md does not record "
            f"that. A reader following the old warning would treat a correct "
            f"scanner result as a known false positive."
        )
        assert "should not appear" in notices, (
            "the notices should say that the scanner hit is not expected on this "
            "version, not merely that it once was"
        )
    else:
        assert "`License: GPLv2`" in notices, (
            f"primer3-py {installed} declares v2-only, which scanners will read "
            f"as a conflict with GPL-3.0-or-later. THIRD_PARTY_NOTICES.md must "
            f"keep warning about it."
        )


def test_the_notices_warn_against_citing_the_licence_appendix():
    """The trap that was fallen into once is written down, so it is not fallen into again."""
    notices = _notices()
    assert "How to Apply These Terms to Your New Programs" in notices, (
        "THIRD_PARTY_NOTICES.md should say why the wheel's LICENSE file is not the "
        "evidence: the or-later words in it belong to the GPL v2 appendix template."
    )
    assert "libprimer3.c" in notices, (
        "THIRD_PARTY_NOTICES.md should cite the source file the grant was read from."
    )
