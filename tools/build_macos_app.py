"""Build CloneOne.app for this Mac with PyInstaller (Apple silicon).

    .venv/bin/python tools/build_macos_app.py            # build dist/CloneOne.app
    .venv/bin/python tools/build_macos_app.py --install  # and copy it to ~/Applications

The app is signed ad-hoc unless an identity is given, which is enough to run on
the Mac that built it. A copy meant for anyone else needs a Developer ID and
notarising, or macOS refuses the first open:

    .venv/bin/python tools/build_macos_app.py \\
        --sign-identity "Developer ID Application: NAME (TEAMID)" \\
        --notarize --keychain-profile cloneone-notary --package

--package writes the zip people download and checks the copy that comes out of
it. Make the release artifact this way rather than by hand: plain
``zip -r`` stores what a symlink points at instead of the link, which flattens
Qt's frameworks and breaks their seal.

The profile is one stored beforehand, which is also where the app-specific
password stays, out of this repository and out of the shell history:

    xcrun notarytool store-credentials cloneone-notary \\
        --apple-id <apple id> --team-id <TEAMID> --password <app-specific password>

CLONEONE_SIGN_IDENTITY and CLONEONE_NOTARY_PROFILE set the same two values.

Installing moves an existing ~/Applications/CloneOne.app to the Trash first;
nothing is deleted.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from checksums import SUMS_NAME, write_sums

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "packaging" / "CloneOne.spec"
ENTITLEMENTS = ROOT / "packaging" / "CloneOne.entitlements"
LOGO = ROOT / "cloneone" / "assets" / "cloneone_logo.png"
TRIAL_PUBLIC_KEY = ROOT / "cloneone" / "data" / "trial_public_key.json"
REPOSITORY = "https://github.com/sayed6a/CloneOne"
ICON_SIZES = (16, 32, 128, 256, 512)
AD_HOC = "-"
SIGN_IDENTITY_ENV = "CLONEONE_SIGN_IDENTITY"
NOTARY_PROFILE_ENV = "CLONEONE_NOTARY_PROFILE"
# Mach-O and universal-binary headers, in both byte orders.
MACHO_MAGIC = (b"\xcf\xfa\xed\xfe", b"\xce\xfa\xed\xfe", b"\xca\xfe\xba\xbe", b"\xbe\xba\xfe\xca")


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


def check_primer3() -> None:
    """The Mac app carries Primer3; a build without it would lose primer design.

    It was left out while CloneOne was not GPL-licensed. CloneOne is now
    GPL-3.0-or-later and Primer3 grants version 2 or later, so the two travel
    together, as they already do on Windows.
    """
    from importlib.util import find_spec

    if find_spec("primer3") is None:
        raise SystemExit(
            "primer3-py is not installed in this Python, and the Mac app carries it.\n"
            "    .venv/bin/python -m pip install primer3-py"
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


def source_note_text(version: str, commit: str) -> str:
    """Where the source of this exact build is, as the GPL asks a binary to say.

    The Mac app carried no such note until Primer3 was bundled, which is when
    the obligation stopped being hypothetical: the app now distributes two
    separate bodies of GPL code, CloneOne's own and Primer3's.
    """
    where = f"{REPOSITORY}/tree/{commit}" if commit else REPOSITORY
    return (
        f"CloneOne {version} for macOS\n\n"
        "CloneOne is free software under the GNU General Public License, version 3 or\n"
        "later (GPL-3.0.txt). The complete source code of this build is at:\n\n"
        f"    {where}\n\n"
        "Primer3 and primer3-py (GPL-2.0.txt) are included; their C and Cython source\n"
        "travels inside this program, in Contents/Resources/primer3/ (reachable\n"
        "also as Contents/Frameworks/primer3/, which symlinks to it).\n"
        "Qt for Python (PySide6) is used under the LGPL v3 (LGPL-3.0.txt); its libraries\n"
        "are separate files in Contents/Frameworks and may be replaced. See\n"
        "THIRD_PARTY_NOTICES.md for every component and its licence.\n"
    )


def app_version() -> str:
    text = (ROOT / "cloneone" / "__init__.py").read_text(encoding="utf-8")
    found = re.search(r'__version__\s*=\s*"([^"]+)"', text)
    if found is None:
        raise SystemExit("cloneone/__init__.py carries no __version__.")
    return found.group(1)


def pyinstaller_command(spec: Path, dist: Path, work: Path) -> list[str]:
    return [
        sys.executable, "-m", "PyInstaller", "--noconfirm", "--clean",
        "--distpath", str(dist), "--workpath", str(work), str(spec),
    ]  # fmt: skip


def codesign_command(
    target: Path, identity: str = AD_HOC, *, entitlements: Path | None = None
) -> list[str]:
    """How to sign one thing: ad-hoc for this Mac, or with a real identity.

    A real identity brings the hardened runtime and a timestamp, both of which
    notarising requires. ``--deep`` is not used with one: Apple keeps it for
    testing, and it does not give a bundle's nested code its own signature
    properly, so ``sign_app`` walks the nested binaries itself.
    """

    if identity == AD_HOC:
        return ["codesign", "--force", "--deep", "--sign", AD_HOC, str(target)]
    command = ["codesign", "--force", "--options", "runtime", "--timestamp", "--sign", identity]
    if entitlements is not None:
        command += ["--entitlements", str(entitlements)]
    return [*command, str(target)]


def is_macho(path: Path) -> bool:
    """True for a file macOS loads as code, which must be signed on its own."""

    try:
        with open(path, "rb") as handle:
            return handle.read(4) in MACHO_MAGIC
    except OSError:
        return False


def inner_binaries(app: Path) -> list[Path]:
    """Every file inside the bundle that macOS loads as code."""

    return [
        path
        for path in Path(app).rglob("*")
        if not path.is_symlink() and path.is_file() and is_macho(path)
    ]


def signing_targets(app: Path) -> list[Path]:
    """What to sign inside the bundle, deepest first, before the bundle itself.

    Signing a container invalidates the signature of anything signed inside it
    afterwards, so the order matters: the deepest code goes first and the app
    last. Symlinks are skipped, since the file they point at is here already.

    A framework is signed as the bundle it is, not as the binary inside it:
    PySide6 ships Qt as real frameworks, each with its own ``_CodeSignature``
    and ``Resources``, and signing the bare binary would leave that stale and
    the framework's seal broken.
    """

    app = Path(app)
    targets = set()
    for binary in inner_binaries(app):
        container = next(
            (parent for parent in reversed(binary.parents) if parent.suffix == ".framework"),
            None,
        )
        targets.add(container if container is not None and container != app else binary)
    return sorted(targets, key=lambda path: (-len(path.parts), str(path)))


def sign_app(
    app: Path,
    identity: str = AD_HOC,
    *,
    entitlements: Path | None = ENTITLEMENTS,
    run=subprocess.run,
) -> None:
    """Sign the bundle, then check the signature macOS will check."""

    if identity != AD_HOC:
        for target in signing_targets(app):
            run(codesign_command(target, identity), check=True)
    run(codesign_command(app, identity, entitlements=entitlements), check=True)
    run(["codesign", "--verify", "--deep", "--strict", str(app)], check=True)


def signing_identities(run=subprocess.run) -> list[str]:
    """The code-signing identities this Mac's keychains hold, by name."""

    found = run(
        ["security", "find-identity", "-v", "-p", "codesigning"],
        capture_output=True, text=True, encoding="utf-8", check=False,
    )  # fmt: skip
    return re.findall(r'"([^"]+)"', found.stdout or "")


def check_signing_identity(identity: str, *, identities: list[str] | None = None) -> None:
    """Stop before a long build when the identity is not on this Mac.

    ``codesign`` takes a name, part of one, or a certificate's SHA-1 hash; a
    hash is passed straight through rather than looked for by name.
    """

    if identity == AD_HOC or re.fullmatch(r"[0-9A-Fa-f]{40}", identity):
        return
    names = signing_identities() if identities is None else identities
    if any(identity in name for name in names):
        return
    known = "\n".join(f"    {name}" for name in names) or "    (none)"
    raise SystemExit(
        f"No code-signing identity on this Mac matches {identity!r}. These were found:\n"
        f"{known}\n"
        "A Developer ID Application certificate comes from the Apple Developer\n"
        "account that holds the membership; download it and open it to add it to\n"
        "the login keychain."
    )


def notarize_commands(app: Path, archive: Path, profile: str) -> list[list[str]]:
    """Send the app to Apple, wait for the answer, then staple it to the app.

    Stapling is what lets the app open on a Mac that is offline: without it,
    the first open needs a round trip to Apple to learn the app is notarised.
    """

    return [
        ["ditto", "-c", "-k", "--keepParent", str(app), str(archive)],
        ["xcrun", "notarytool", "submit", str(archive), "--keychain-profile", profile, "--wait"],
        ["xcrun", "stapler", "staple", str(app)],
        ["spctl", "--assess", "--type", "execute", "--verbose=4", str(app)],
    ]


def app_version(root: Path = ROOT) -> str:
    """The version the app will report, read without importing the package."""

    text = (root / "cloneone" / "__init__.py").read_text(encoding="utf-8")
    return re.search(r'__version__\s*=\s*"([^"]+)"', text).group(1)


def artifact_name(version: str) -> str:
    """``CloneOne-2.21.0-macos-arm64.zip`` - the name a download carries."""

    return f"CloneOne-{version}-macos-arm64.zip"


def package_commands(
    app: Path, archive: Path, unpacked: Path, *, notarized: bool
) -> list[list[str]]:
    """Write the download, then check the copy that comes out of it.

    ``ditto`` is not a preference. Plain ``zip -r`` stores what a symlink points
    at rather than the link itself, and PySide6 ships Qt as real frameworks held
    together by symlinks: ``Versions/Current``, and the binary and ``Resources``
    links beside it. Flatten those and ``codesign`` calls the bundle format
    ambiguous and refuses the whole app. Measured on a bundle with one framework:
    plain ``zip -r`` left no symlinks and failed verification, ``ditto`` kept all
    three and passed.

    What is verified is the app that comes back out of the zip, not the one that
    went in: the point is to catch an archive that did not carry the signature.
    ``spctl`` is asked only about a notarised app, since it cannot pass for one
    Apple has never seen; an ad-hoc build still has a signature to keep, and
    ``codesign --verify`` is what checks it survived.
    """

    checked = str(unpacked / app.name)
    commands = [
        ["ditto", "-c", "-k", "--keepParent", str(app), str(archive)],
        ["ditto", "-x", "-k", str(archive), str(unpacked)],
        ["codesign", "--verify", "--deep", "--strict", checked],
    ]
    if notarized:
        commands.append(["spctl", "--assess", "--type", "execute", "--verbose=4", checked])
    return commands


def package_app(
    app: Path, dist: Path, work: Path, *, notarized: bool, run=subprocess.run
) -> tuple[Path, Path]:
    """Make the release zip and its checksum list; return both paths.

    An unpacked copy from an earlier run is removed first, or the check would
    pass on a stale app while the new zip went out unexamined.
    """

    app = Path(app)
    archive = Path(dist) / artifact_name(app_version())
    unpacked = Path(work) / "packaged"
    shutil.rmtree(unpacked, ignore_errors=True)
    archive.parent.mkdir(parents=True, exist_ok=True)
    archive.unlink(missing_ok=True)
    for command in package_commands(app, archive, unpacked, notarized=notarized):
        run(command, check=True)
    return archive, write_sums(Path(dist) / SUMS_NAME, [archive])


def _pixel_size(png: Path) -> tuple[int, int]:
    output = subprocess.run(
        ["sips", "-g", "pixelWidth", "-g", "pixelHeight", str(png)],
        check=True, capture_output=True, text=True, encoding="utf-8",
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
        # Local time, said explicitly: this names a bundle in the builder's
        # own Trash, so their clock is the right one.
        stamp = datetime.now().astimezone().strftime("%Y-%m-%d %H.%M.%S")
        shutil.move(str(target), str(trash / f"CloneOne {stamp}.app"))
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copytree(app, target, symlinks=True)
    return target


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build CloneOne.app for this Mac.")
    parser.add_argument("--install", action="store_true", help="copy the app to ~/Applications")
    parser.add_argument("--dist", type=Path, default=ROOT / "dist")
    parser.add_argument("--work", type=Path, default=ROOT / "build" / "pyinstaller")
    parser.add_argument(
        "--sign-identity",
        default=os.environ.get(SIGN_IDENTITY_ENV, AD_HOC),
        help="a Developer ID Application identity; the default signs ad-hoc, for this Mac only",
    )
    parser.add_argument(
        "--notarize", action="store_true", help="send the signed app to Apple and staple the answer"
    )
    parser.add_argument(
        "--package",
        action="store_true",
        help="write the zip people download and check the app that comes out of it",
    )
    parser.add_argument(
        "--keychain-profile",
        default=os.environ.get(NOTARY_PROFILE_ENV, ""),
        help="the notarytool credentials to use, stored with notarytool store-credentials",
    )
    args = parser.parse_args(argv)
    # Both checks come before the build, which takes minutes.
    if args.notarize and args.sign_identity == AD_HOC:
        raise SystemExit(
            "Notarising needs a Developer ID: an ad-hoc signature has no identity behind it.\n"
            "Pass --sign-identity, or build without --notarize for this Mac."
        )
    if args.notarize and not args.keychain_profile:
        raise SystemExit(
            "Notarising needs --keychain-profile: the name given to\n"
            "    xcrun notarytool store-credentials <name> --apple-id ... --team-id ...\n"
            "so that no password is written into this command or the repository."
        )
    check_signing_identity(args.sign_identity)
    check_trial_public_key()
    check_primer3()
    icns = make_icns(LOGO, args.work / "icon")
    args.work.mkdir(parents=True, exist_ok=True)
    source_note = args.work / "SOURCE.txt"
    source_note.write_text(source_note_text(app_version(), git_commit()), encoding="utf-8")
    env = dict(os.environ, CLONEONE_ICON=str(icns), CLONEONE_SOURCE_NOTE=str(source_note))
    subprocess.run(pyinstaller_command(SPEC, args.dist, args.work), cwd=ROOT, env=env, check=True)
    app = args.dist / "CloneOne.app"
    sign_app(app, args.sign_identity)
    if args.sign_identity == AD_HOC:
        print(f"Built {app}, signed ad-hoc: it will open on this Mac, not on another.")
    else:
        print(f"Built {app}, signed by {args.sign_identity}")
    if args.notarize:
        for command in notarize_commands(
            app, args.work / "CloneOne-notarize.zip", args.keychain_profile
        ):
            subprocess.run(command, check=True)
        print(f"Notarised and stapled {app}")
    if args.package:
        archive, sums = package_app(app, args.dist, args.work, notarized=args.notarize)
        print(f"Wrote {archive}\nWrote {sums}")
        if not args.notarize:
            print(
                "The signature survived the zip, but the app is not notarised: macOS will "
                "still stop the first open."
            )
    if args.install:
        print(f"Installed {install(app)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
