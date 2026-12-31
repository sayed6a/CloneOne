"""Build CloneOne for Windows with PyInstaller, then zip it and make an installer.

Run on Windows (x64), from the repository, in a Python that has CloneOne's
desktop extra, primer3-py and PyInstaller installed:

    python tools/build_windows_app.py                 # dist/CloneOne, the zip and the installer
    python tools/build_windows_app.py --no-installer  # skip the installer

The installer needs Inno Setup 6 (https://jrsoftware.org/isinfo.php); its
compiler is found on PATH, in INNO_SETUP_COMPILER, or where Inno Setup puts
it by default. GitHub's Windows runners have it already.

The program is not code-signed: Windows SmartScreen warns the first time it
is opened ("Windows protected your PC" › More info › Run anyway) until it is
signed with a code-signing certificate.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "packaging" / "CloneOne-windows.spec"
INSTALLER_SCRIPT = ROOT / "packaging" / "windows" / "CloneOne.iss"
LOGO = ROOT / "cloneone" / "assets" / "cloneone_logo.png"
ICON_SIZES = (16, 24, 32, 48, 64, 128, 256)
REPOSITORY = "https://github.com/sayed6a/CloneOne"
INNO_DEFAULTS = (
    Path(os.environ.get("ProgramFiles(x86)", r"C:\Program Files (x86)")) / "Inno Setup 6",
    Path(os.environ.get("ProgramFiles", r"C:\Program Files")) / "Inno Setup 6",
    Path(os.environ.get("LOCALAPPDATA", "")) / "Programs" / "Inno Setup 6",
)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_macos_app import check_trial_public_key, pyinstaller_command  # noqa: E402
from checksums import SUMS_NAME, write_sums  # noqa: E402


def app_version(root: Path = ROOT) -> str:
    text = (root / "cloneone" / "__init__.py").read_text(encoding="utf-8")
    return re.search(r'__version__\s*=\s*"([^"]+)"', text).group(1)


def artifact_name(version: str, kind: str) -> str:
    """``CloneOne-2.20.0-windows-x64.zip`` or ``CloneOne-2.20.0-windows-x64-setup``."""
    return f"CloneOne-{version}-windows-x64{'-setup' if kind == 'setup' else '.zip'}"


def check_primer3() -> None:
    """The Windows app carries Primer3; a build without it would lose primer design."""
    from importlib.util import find_spec

    if find_spec("primer3") is None:
        raise SystemExit(
            "primer3-py is not installed in this Python, and the Windows app carries it.\n"
            "    python -m pip install primer3-py"
        )


def make_ico(png: Path, out_dir: Path) -> Path:
    """A Windows .ico from the CloneOne logo, padded to a white square."""
    from PIL import Image

    out_dir.mkdir(parents=True, exist_ok=True)
    logo = Image.open(png).convert("RGBA")
    side = max(logo.size)
    square = Image.new("RGBA", (side, side), (255, 255, 255, 255))
    square.paste(logo, ((side - logo.width) // 2, (side - logo.height) // 2), logo)
    ico = out_dir / "CloneOne.ico"
    square.save(ico, format="ICO", sizes=[(size, size) for size in ICON_SIZES])
    return ico


def version_tuple(version: str) -> tuple[int, int, int, int]:
    numbers = [int(part) for part in re.findall(r"\d+", version)[:4]]
    return tuple(numbers + [0] * (4 - len(numbers)))  # type: ignore[return-value]


def version_file_text(version: str) -> str:
    """The file properties Windows shows for CloneOne.exe, in PyInstaller's format."""
    numbers = version_tuple(version)
    strings = {
        "CompanyName": "CloneOne",
        "FileDescription": "CloneOne",
        "FileVersion": version,
        "InternalName": "CloneOne",
        "LegalCopyright": "Copyright (c) 2026 Sayed Abdullah. GPL-3.0-or-later.",
        "OriginalFilename": "CloneOne.exe",
        "ProductName": "CloneOne",
        "ProductVersion": version,
    }
    entries = ",\n".join(f"          StringStruct({k!r}, {v!r})" for k, v in strings.items())
    return f"""VSVersionInfo(
  ffi=FixedFileInfo(filevers={numbers}, prodvers={numbers}, mask=0x3f, flags=0x0,
                    OS=0x40004, fileType=0x1, subtype=0x0, date=(0, 0)),
  kids=[
    StringFileInfo([
      StringTable('040904B0', [
{entries}
      ])
    ]),
    VarFileInfo([VarStruct('Translation', [1033, 1200])])
  ]
)
"""


def source_note_text(version: str, commit: str) -> str:
    """Where the source of this exact build is, as the GPL asks a binary to say."""
    where = f"{REPOSITORY}/tree/{commit}" if commit else REPOSITORY
    return (
        f"CloneOne {version} for Windows\n\n"
        "CloneOne is free software under the GNU General Public License, version 3 or\n"
        "later (GPL-3.0.txt). The complete source code of this build is at:\n\n"
        f"    {where}\n\n"
        "Primer3 and primer3-py (GPL-2.0.txt) are included; their C and Cython source\n"
        "travels inside this program, in the folder _internal\\primer3\\.\n"
        "Qt for Python (PySide6) is used under the LGPL v3 (LGPL-3.0.txt); its DLLs are\n"
        "separate files in _internal\\PySide6 and may be replaced. See\n"
        "THIRD_PARTY_NOTICES.md for every component and its licence.\n"
    )


def git_commit(root: Path = ROOT) -> str:
    sha = os.environ.get("GITHUB_SHA", "")
    if sha:
        return sha
    try:
        done = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=root,
            capture_output=True,
            text=True,
            encoding="utf-8",
            check=False,
        )
    except OSError:
        return ""
    return done.stdout.strip() if done.returncode == 0 else ""


def zip_folder(folder: Path, archive: Path) -> Path:
    """Zip ``folder`` so that it unpacks as one folder named like it."""
    archive.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as handle:
        for path in sorted(folder.rglob("*")):
            if path.is_file():
                handle.write(path, Path(folder.name) / path.relative_to(folder))
    return archive


def find_inno_compiler(environ=os.environ, which=shutil.which) -> Path | None:
    configured = environ.get("INNO_SETUP_COMPILER")
    if configured and Path(configured).is_file():
        return Path(configured)
    on_path = which("iscc") or which("ISCC.exe")
    if on_path:
        return Path(on_path)
    for folder in INNO_DEFAULTS:
        candidate = folder / "ISCC.exe"
        if candidate.is_file():
            return candidate
    return None


def installer_command(
    compiler: Path, script: Path, *, version: str, source: Path, output: Path, icon: Path
) -> list[str]:
    return [
        str(compiler),
        f"/DAppVersion={version}",
        f"/DSourceDir={source}",
        f"/DOutputDir={output}",
        f"/DOutputBase={artifact_name(version, 'setup')}",
        f"/DIconFile={icon}",
        f"/DLicenseFile={ROOT / 'LICENSE'}",
        str(script),
    ]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build CloneOne for Windows.")
    parser.add_argument("--dist", type=Path, default=ROOT / "dist" / "windows")
    parser.add_argument("--work", type=Path, default=ROOT / "build" / "pyinstaller-windows")
    parser.add_argument("--no-installer", action="store_true", help="skip the Inno Setup step")
    args = parser.parse_args(argv)
    if sys.platform != "win32":
        raise SystemExit("Build the Windows app on Windows; PyInstaller does not cross-compile.")
    check_trial_public_key()
    check_primer3()
    compiler = None if args.no_installer else find_inno_compiler()
    if not args.no_installer and compiler is None:
        raise SystemExit(
            "Inno Setup 6 was not found. Install it from https://jrsoftware.org/isinfo.php,\n"
            "set INNO_SETUP_COMPILER to ISCC.exe, or pass --no-installer."
        )

    version = app_version()
    work = args.work
    icon = make_ico(LOGO, work / "icon")
    version_file = work / "version_info.txt"
    version_file.write_text(version_file_text(version), encoding="utf-8")
    source_note = work / "SOURCE.txt"
    source_note.write_text(source_note_text(version, git_commit()), encoding="utf-8")
    env = dict(
        os.environ,
        CLONEONE_ICON=str(icon),
        CLONEONE_VERSION_FILE=str(version_file),
        CLONEONE_SOURCE_NOTE=str(source_note),
    )
    subprocess.run(pyinstaller_command(SPEC, args.dist, work), cwd=ROOT, env=env, check=True)
    app = args.dist / "CloneOne"
    if not (app / "CloneOne.exe").is_file():
        raise SystemExit(f"PyInstaller finished but {app / 'CloneOne.exe'} is missing.")
    print(f"Built {app}")

    archive = zip_folder(app, args.dist / artifact_name(version, "zip"))
    print(f"Zipped {archive}")
    if compiler is not None:
        command = installer_command(
            compiler, INSTALLER_SCRIPT, version=version, source=app, output=args.dist, icon=icon
        )
        subprocess.run(command, cwd=ROOT, check=True)
        print(f"Installer {args.dist / (artifact_name(version, 'setup') + '.exe')}")

    # The programs are not code-signed, so the digests are the only thing a
    # person downloading one can check it against. Record whatever was built,
    # not whatever was expected: a skipped installer must not leave a line
    # promising a file that is not there.
    handed_out = sorted(
        path
        for path in args.dist.iterdir()
        if path.is_file() and path.suffix in {".exe", ".zip"} and path.name != SUMS_NAME
    )
    if handed_out:
        sums = write_sums(args.dist / SUMS_NAME, handed_out)
        print(f"Digests {sums}")
        print(sums.read_text(encoding="utf-8"), end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
