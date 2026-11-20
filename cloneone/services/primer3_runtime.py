"""Reaching Primer3, which CloneOne uses but does not carry.

Every module that needs Primer3 asks for it here rather than importing it at
the top of the file, so that CloneOne opens, and every tool that does not
need it works, on a Mac where it is not installed. What needs it says so.
"""

from __future__ import annotations

from cloneone.extras import PRIMER3

PRIMER3_MISSING = (
    "Primer3 is not installed. CloneOne does not carry it because it is published under the "
    "GNU General Public Licence version 2, which asks that software distributed with it be "
    "distributed under the same licence. Install primer3-py and this works again."
)


def has_primer3() -> bool:
    """True when Primer3 can be used right now."""

    return PRIMER3.available()


def primer3_module():
    """The Primer3 bindings, or a clear refusal where they are not installed."""

    try:
        import primer3
    except ImportError as exc:  # pragma: no cover - the message is the point
        raise RuntimeError(PRIMER3_MISSING) from exc
    return primer3


def primer3_version() -> str:
    """What is installed, or an empty string where nothing is."""

    if not has_primer3():
        return ""
    return str(getattr(primer3_module(), "__version__", "installed"))


def missing_message() -> str:
    """What to tell someone whose Mac has no Primer3."""

    return PRIMER3.explain()


def install_command() -> str:
    """The line that installs Primer3 for CloneOne."""

    return PRIMER3.install_command()
