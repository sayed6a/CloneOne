"""Software CloneOne can use but does not carry.

Primer3 — the program behind every melting temperature, hairpin, dimer and
designed primer in CloneOne — is published under the GNU General Public
Licence version 2 or later. The Windows app carries it. The Mac app still
leaves it out, from the time CloneOne was not GPL-licensed: there the tools
that need it say what to install and why, and start working the moment it is
there.

Nothing here is a judgement about the licence. Primer3 is excellent work,
freely given on terms its authors chose; this module is how CloneOne respects
those terms while keeping its own.

An extra is installed into a folder of the person's own, which CloneOne puts
on the import path at startup. A frozen application carries no pip, so the
install is done by a Python on the person's computer, asking pip for the wheel
built for the Python CloneOne itself runs.
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

from cloneone.desktop import host

EXTRAS_DIR_NAME = "Extras"
#: The command that starts Python where the person types commands.
PYTHON_COMMAND = "py -3" if host.IS_WINDOWS else "python3"


@dataclass(frozen=True)
class Extra:
    """An optional package, why it is not bundled, and how to put it there."""

    package: str
    module: str
    purpose: str
    licence: str
    reason: str

    def available(self) -> bool:
        """True when the package can be imported right now."""

        from importlib.util import find_spec

        try:
            return find_spec(self.module) is not None
        except (ImportError, ValueError):
            return False

    def install_command(self, directory: Path | None = None) -> str:
        """The one line that installs it, for the person to copy and run."""

        target = directory or extras_dir()
        version = f"{sys.version_info.major}.{sys.version_info.minor}"
        return (
            f'{PYTHON_COMMAND} -m pip install --target "{target}" '
            f"--python-version {version} --only-binary=:all: {self.package}"
        )

    def explain(self) -> str:
        """What is missing, what it is for, and why CloneOne does not carry it."""

        return (
            f"{self.purpose} needs {self.package}, which CloneOne does not install for you: "
            f"{self.reason} Install it once with the line below in {host.COMMAND_LINE}, then close this "
            "tab and open the tool again."
        )


PRIMER3 = Extra(
    package="primer3-py",
    module="primer3",
    purpose="Primer design and oligo thermodynamics",
    licence="GNU GPL v2",
    reason=(
        "it is published under the GNU General Public Licence version 2, which asks that "
        "software distributed with it be distributed under the same licence."
    ),
)

EXTRAS = (PRIMER3,)


def extras_dir() -> Path:
    """Where CloneOne looks for the extras, whether or not it exists yet."""

    return host.support_dir() / EXTRAS_DIR_NAME


def enable(directory: Path | None = None) -> Path:
    """Put the extras folder on the import path. Call this before any import.

    The folder is added at the front, so an extra the person installed is the
    one that is used. Returns the folder, made if it was not there.
    """

    target = Path(directory) if directory is not None else extras_dir()
    try:
        target.mkdir(parents=True, exist_ok=True)
    except OSError:
        return target  # a read-only home still leaves what is already there
    path = str(target)
    if path not in sys.path:
        sys.path.insert(0, path)
    return target


def available(extra: Extra = PRIMER3) -> bool:
    return extra.available()


def missing() -> list[Extra]:
    """The extras that are not installed, in the order they are listed."""

    return [extra for extra in EXTRAS if not extra.available()]
