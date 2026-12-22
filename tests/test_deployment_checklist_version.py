"""The deployment checklist must not name a version of its own.

Finding 5 of docs/EXTERNAL_AUDIT_2026-12-22-PERPLEXITY.md: the checklist still
required `cloneone.__version__` and `pyproject.toml` to report 1.1.0 while the
package reported 2.21.0, so an operator following it could have rejected a
valid release. A number written into current deployment guidance is read as
current long after it stops being true, and the only durable fix is for the
file to hold no version at all: the operator reads it from the package.

A release catalogue date such as `2026.08.29-r1` is not a version and stays.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CHECKLIST = ROOT / "docs" / "STREAMLIT_DEPLOYMENT_CHECKLIST.md"

# Three short numeric groups: 1.1.0 and 2.21.0 match, the catalogue date
# 2026.08.29 does not, and neither does a two-part number such as Python 3.12.
VERSION = re.compile(r"\b\d{1,3}\.\d{1,3}\.\d{1,3}\b")


def test_the_checklist_exists():
    assert CHECKLIST.is_file()


def test_the_checklist_names_no_version():
    found = sorted(set(VERSION.findall(CHECKLIST.read_text(encoding="utf-8"))))
    assert not found, (
        "The deployment checklist names "
        + ", ".join(found)
        + ". Current deployment guidance must not carry a version number: it goes "
        "stale silently. Say which release is being deployed instead."
    )


def test_the_checklist_still_requires_the_versions_to_agree():
    """Removing the stale number must not remove the check it was making."""
    text = CHECKLIST.read_text(encoding="utf-8").lower()
    assert "cloneone.__version__" in text
    assert "pyproject.toml" in text
    assert "the same version" in text


@pytest.mark.parametrize(
    "source",
    [
        Path("pyproject.toml"),
        Path("cloneone") / "__init__.py",
        Path("CITATION.cff"),
    ],
)
def test_the_version_the_operator_reads_is_one_number(source):
    """The checklist sends the operator to these three; they must agree."""
    import cloneone

    text = (ROOT / source).read_text(encoding="utf-8")
    assert cloneone.__version__ in text, (
        f"{source} does not report {cloneone.__version__}"
    )
