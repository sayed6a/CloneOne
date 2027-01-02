"""Reaching Foldseek, which CloneOne uses but does not carry.

Foldseek compares one protein's structure against a database of structures by
describing each residue's tertiary contacts as a letter in a structural
alphabet, which turns structure comparison into sequence comparison and makes
it four to five orders of magnitude faster than the structural aligners it
replaces. It is published under the GNU General Public Licence version 3 --
the same licence as CloneOne -- so carrying it would raise no licence question
at all. It is left out for size: the binary and the databases it searches are
far larger than this application, and most people will never run a structure
search.

Everything that needs Foldseek asks for it here, so CloneOne opens and every
tool that does not need it works on a machine where it is not installed. What
needs it says so, and says how to get it.

Nothing in this module runs a search; it only finds the program and reports
what is there. The search itself, and what may be concluded from it, is in
:mod:`cloneone.services.structure_homology`.

Source
------
- van Kempen M, Kim SS, Tumescheit C, et al. Fast and accurate protein
  structure search with Foldseek. Nat Biotechnol 2024;42(2):243-246.
"""

from __future__ import annotations

import shutil
import subprocess

EXECUTABLE = "foldseek"

FOLDSEEK_MISSING = (
    "Foldseek is not installed. CloneOne does not carry it -- not for its licence, which "
    "is the GNU General Public Licence version 3, the same as CloneOne's, but because the "
    "program and the structure databases it searches are far larger than this application. "
    "Install it with `conda install -c bioconda foldseek`, or take a binary from "
    "github.com/steineggerlab/foldseek, and this works again."
)

DATABASE_MISSING = (
    "A structure database has to be downloaded once before anything can be searched "
    "against it. `foldseek databases PDB pdb tmp` fetches the Protein Data Bank; "
    "`foldseek databases Alphafold/Swiss-Prot afdb tmp` fetches the reviewed part of "
    "AlphaFold DB. Both are large, and both are downloaded by Foldseek, not by CloneOne."
)

PROSTT5_MISSING = (
    "Searching from a plain amino-acid sequence needs Foldseek's ProstT5 weights, which "
    "translate a sequence into the structural alphabet without any structure being "
    "predicted or folded. `foldseek databases ProstT5 weights tmp` downloads them once. "
    "Without them, a search needs a structure file as its query."
)


def foldseek_path() -> str:
    """Where Foldseek is on this machine, or an empty string if it is not."""

    return shutil.which(EXECUTABLE) or ""


def has_foldseek() -> bool:
    """True when a structure search can be run right now."""

    return bool(foldseek_path())


def require_foldseek() -> str:
    """The path to Foldseek, or a clear refusal where it is not installed."""

    path = foldseek_path()
    if not path:
        raise RuntimeError(FOLDSEEK_MISSING)
    return path


def foldseek_version(*, run=subprocess.run, timeout_s: float = 10.0) -> str:
    """What is installed, as Foldseek reports it, or an empty string.

    Foldseek's documentation names no version flag, so this asks and accepts
    whatever comes back rather than insisting on a shape. A version that cannot
    be read is reported as ``installed`` -- which is true and checkable -- and
    never as a number this module invented.
    """

    path = foldseek_path()
    if not path:
        return ""
    try:
        done = run(
            [path, "version"],
            capture_output=True,
            text=True,
            encoding="utf-8",
            timeout=timeout_s,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return "installed"
    reported = (getattr(done, "stdout", "") or "").strip().splitlines()
    if getattr(done, "returncode", 1) == 0 and reported:
        return reported[0].strip() or "installed"
    return "installed"


def runtime_report(*, run=subprocess.run) -> dict:
    """What CloneOne can say about the installed Foldseek, for a result record."""

    path = foldseek_path()
    return {
        "program": "Foldseek",
        "available": bool(path),
        "path": path,
        "version": foldseek_version(run=run) if path else "",
        "licence": "GNU GPL v3.0",
        "carried_by_cloneone": False,
        "reason": "" if path else FOLDSEEK_MISSING,
    }
