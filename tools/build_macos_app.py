"""Build CloneOne.app for this Mac with PyInstaller (ad-hoc signed, Apple silicon).

    .venv/bin/python tools/build_macos_app.py            # build dist/CloneOne.app
    .venv/bin/python tools/build_macos_app.py --install  # and copy it to ~/Applications

Installing moves an existing ~/Applications/CloneOne.app to the Trash first;
nothing is deleted.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "packaging" / "CloneOne.spec"
LOGO = ROOT / "cloneone" / "assets" / "cloneone_logo.png"
TRIAL_PUBLIC_KEY = ROOT / "cloneone" / "data" / "trial_public_key.json"
ICON_SIZES = (16, 32, 128, 256, 512)


def check_trial_public_key(path: Path = TRIAL_PUBLIC_KEY, codes_file: Path | None = None) -> None:
    """A built app must carry the public key that checks trial keys.

    Without it the app could check no key, so the build stops here rather
    than producing an app that opens as damaged.
    """
    sys.path.insert(0, str(ROOT))
    from cloneone.licensing.keys import (
        CODES_FILE,
        KeyRejected,
        load_codes,
        load_public_key,
        read_key,
    )

    public = load_public_key(path)
    if public is None:
        raise SystemExit(
            f"{path} is missing or unreadable. Create the trial signing key first:\n"
            "    .venv/bin/python tools/trial_keys.py init --private-key <a path outside "
            "this project>"
        )
    # Every short code must stand for a key this public key accepts.
    for signed in load_codes(codes_file or CODES_FILE).values():
        try:
            read_key(signed, public)
        except KeyRejected as problem:
            raise SystemExit(f"A code in {codes_file or CODES_FILE} is not valid: {problem}")


def pyinstaller_command(spec: Path, dist: Path, work: Path) -> list[str]:
    return [
        sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean",
        "--distpath", str(dist), "--workpath", str(work), str(spec),
    ]  # fmt: skip


def codesign_command(app: Path) -> list[str]:
    return ["codesign", "--force", "--deep", "--sign", "-", str(app)]


def _pixel_size(png: Path) -> tuple[int, int]:
    output = subprocess.run(
        ["sips", "-g", "pixelWidth", "-g", "pixelHeight", str(png)],
        check=True, capture_output=True, text=True,
    ).stdout  # fmt: skip
    values = {
        line.split(":")[0].strip(): int(line.split(":")[1]) for line in output.splitlines()[1:]
    }
    return values["pixelWidth"], values["pixelHeight"]


def make_icns(png: Path, out_dir: Path) -> Path:
    """An .icns app icon from the CloneOne logo, padded to a white square."""
    out_dir.mkdir(parents=True, exist_ok=True)
    side = max(_pixel_size(png))
    square = out_dir / "square.png"
    subprocess.run(
        ["sips", "--padToHeightWidth", str(side), str(side), "--padColor", "FFFFFF",
         str(png), "--out", str(square)],
        check=True, capture_output=True,
    )  # fmt: skip
    iconset = out_dir / "CloneOne.iconset"
    iconset.mkdir(exist_ok=True)
    for size in ICON_SIZES:
        for scale in (1, 2):
            name = f"icon_{size}x{size}{'@2x' if scale == 2 else ''}.png"
            pixels = str(size * scale)
            subprocess.run(
                ["sips", "-z", pixels, pixels, str(square), "--out", str(iconset / name)],
                check=True, capture_output=True,
            )  # fmt: skip
    icns = out_dir / "CloneOne.icns"
    subprocess.run(["iconutil", "-c", "icns", str(iconset), "-o", str(icns)], check=True)
    return icns


def install(app: Path, *, home: Path | None = None) -> Path:
    """Copy the app to ~/Applications; an older copy goes to the Trash."""
    home = Path(home) if home is not None else Path.home()
    app = Path(app)
    if not app.is_dir():
        raise FileNotFoundError(f"{app} does not exist; build it first.")
    target = home / "Applications" / "CloneOne.app"
    if target.exists():
        trash = home / ".Trash"
        trash.mkdir(exist_ok=True)
        stamp = datetime.now().strftime("%Y-%m-%d %H.%M.%S")
        shutil.move(str(target), str(trash / f"CloneOne {stamp}.app"))
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(app, target, symlinks=True)
    return target


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build CloneOne.app for this Mac.")
    parser.add_argument("--install", action="store_true", help="copy the app to ~/Applications")
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    parser.add_argument("--work", type=Path, default=ROOT / "build" / "pyinstaller")
    args = parser.parse_args(argv)
    check_trial_public_key()
    icns = make_icns(LOGO, args.work / "icon")
    env = dict(os.environ, CLONEONE_ICON=str(icns))
    subprocess.run(pyinstaller_command(SPEC, args.dist, args.work), cwd=ROOT, env=env, check=True)
    app = args.dist / "CloneOne.app"
    subprocess.run(codesign_command(app), check=True)
    subprocess.run(["codesign", "--verify", "--deep", "--strict", str(app)], check=True)
    print(f"Built {app}")
    if args.install:
        print(f"Installed {install(app)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
