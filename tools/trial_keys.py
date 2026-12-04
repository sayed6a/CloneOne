"""Make CloneOne trial keys, on the owner's own Mac.

Once, to create the signing key pair:

    .venv/bin/python tools/trial_keys.py init --private-key ~/CloneOne-signing/trial-private.key

The private key is written where you say, readable only by you, and must be
outside this project so it is never built into the app or committed. The
public half goes to cloneone/data/trial_public_key.json, which the app carries.
Keep a backup of the private key: without it no new key can be made, and a new
pair makes every key issued before it stop working.

For each person who asks for a trial:

    .venv/bin/python tools/trial_keys.py make --private-key ~/CloneOne-signing/trial-private.key \\
        --name "Dr. Jane Doe" --out "Jane Doe.cloneonekey"

Or, for a short code that people type (XXXX-XXXX-XXXX-XXXX):

    .venv/bin/python tools/trial_keys.py code --private-key ~/CloneOne-signing/trial-private.key \\
        --code XXXX-XXXX-XXXX-XXXX

This makes a signed key and files it in cloneone/data/trial_codes.json under a
one-way hash of the code; the code itself is written nowhere in the project.
Build the app afterwards so the code travels with it. Anyone who has the code
can use it, each Mac for its own year.

The key must be opened within 30 days of being made (--activate-days); its year
starts when it is first opened, and it never works after the activate-by day
plus 365 days (--days). Every key made is added to a ledger beside the private
key, so the same person is not given a second trial by mistake.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import secrets
import sys
from datetime import UTC, date, datetime, timedelta
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from cloneone.licensing import ed25519
from cloneone.licensing.keys import (
    CODES_FILE,
    KEY_FILE_SUFFIX,
    PUBLIC_KEY_FILE,
    TrialTerms,
    code_hash,
    load_codes,
    load_public_key,
    make_key,
    normalize_code,
)

DEFAULT_ACTIVATE_DAYS = 30
DEFAULT_DAYS = 365
LEDGER_FIELDS = ("made", "key_id", "name", "issued", "activate_by", "hard_end", "days", "note")


class ToolError(Exception):
    """Something the owner must fix; the message says what."""


def _inside(path: Path, folder: Path) -> bool:
    try:
        path.resolve().relative_to(folder.resolve())
    except ValueError:
        return False
    return True


def ledger_path(private_key: Path) -> Path:
    return private_key.with_name(private_key.name + ".ledger.csv")


def init(private_key: Path, *, public_file: Path = PUBLIC_KEY_FILE, root: Path = ROOT,
         replace: bool = False) -> bytes:  # fmt: skip
    """Create the key pair; return the public key."""
    private_key = Path(private_key).expanduser()
    if _inside(private_key, root):
        raise ToolError(
            f"{private_key} is inside the project. Keep the private key outside it, "
            "so it is never built into the app or committed."
        )
    if private_key.exists():
        raise ToolError(f"{private_key} already exists; it is left as it is.")
    if Path(public_file).exists() and not replace:
        raise ToolError(
            f"The app already has a public key ({public_file}). A new pair makes every key "
            "issued with the old one stop working; pass --replace if that is what you want."
        )
    seed = secrets.token_bytes(ed25519.SEED_SIZE)
    public = ed25519.public_key(seed)
    private_key.parent.mkdir(parents=True, exist_ok=True)
    descriptor = os.open(private_key, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(descriptor, "w", encoding="ascii") as handle:
        handle.write(seed.hex() + "\n")
    Path(public_file).write_text(
        json.dumps({"ed25519": public.hex()}, indent=2) + "\n", encoding="utf-8"
    )
    return public


def read_private_key(private_key: Path, *, public_file: Path = PUBLIC_KEY_FILE) -> bytes:
    try:
        seed = bytes.fromhex(Path(private_key).expanduser().read_text(encoding="ascii").strip())
    except (OSError, ValueError) as exc:
        raise ToolError(f"Cannot read the private key {private_key}: {exc}") from exc
    if len(seed) != ed25519.SEED_SIZE:
        raise ToolError(f"{private_key} is not a CloneOne private key.")
    shipped = load_public_key(public_file)
    if shipped is None:
        raise ToolError("The app has no public key yet. Run init first.")
    if ed25519.public_key(seed) != shipped:
        raise ToolError(
            "This private key does not belong to the public key in the app: "
            "keys made with it would not work."
        )
    return seed


def make(
    private_key: Path,
    *,
    name: str = "",
    issued: date | None = None,
    activate_days: int = DEFAULT_ACTIVATE_DAYS,
    days: int = DEFAULT_DAYS,
    public_file: Path = PUBLIC_KEY_FILE,
    ledger_note: str = "",
) -> tuple[str, TrialTerms]:
    if activate_days < 0 or days <= 0:
        raise ToolError("--activate-days must be 0 or more and --days more than 0.")
    seed = read_private_key(private_key, public_file=public_file)
    issued = issued or datetime.now(UTC).date()
    activate_by = issued + timedelta(days=activate_days)
    terms = TrialTerms(
        key_id=secrets.token_hex(8),
        issued=issued,
        activate_by=activate_by,
        hard_end=activate_by + timedelta(days=days),
        days=days,
        name=name.strip(),
    )
    key_text = make_key(seed, terms)
    _add_to_ledger(ledger_path(Path(private_key).expanduser()), terms, ledger_note)
    return key_text, terms


def add_code(
    private_key: Path,
    code: str,
    *,
    name: str = "",
    issued: date | None = None,
    activate_days: int = DEFAULT_ACTIVATE_DAYS,
    days: int = DEFAULT_DAYS,
    public_file: Path = PUBLIC_KEY_FILE,
    codes_file: Path = CODES_FILE,
) -> TrialTerms:
    """Make a signed key for a short code and file it in the app under the code's hash."""
    normalized = normalize_code(code)
    if normalized is None:
        raise ToolError("A code is 12 to 32 letters and digits; dashes and spaces are ignored.")
    key_text, terms = make(
        private_key,
        name=name,
        issued=issued,
        activate_days=activate_days,
        days=days,
        public_file=public_file,
        ledger_note=f"code ending {normalized[-4:]}",
    )
    codes = load_codes(codes_file)
    codes[code_hash(normalized)] = key_text  # the same code again replaces its key
    Path(codes_file).write_text(
        json.dumps({"codes": dict(sorted(codes.items()))}, indent=2) + "\n", encoding="utf-8"
    )
    return terms


def _add_to_ledger(path: Path, terms: TrialTerms, note: str = "") -> None:
    new = not path.exists()
    with path.open("a", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=LEDGER_FIELDS)
        if new:
            writer.writeheader()
        writer.writerow(
            {
                "made": datetime.now(UTC).isoformat(timespec="seconds"),
                "key_id": terms.key_id,
                "name": terms.name,
                "issued": terms.issued.isoformat(),
                "activate_by": terms.activate_by.isoformat(),
                "hard_end": terms.hard_end.isoformat(),
                "days": terms.days,
                "note": note,
            }
        )


def key_file_text(key_text: str, terms: TrialTerms) -> str:
    who = f" for {terms.name}" if terms.name else ""
    return (
        f"CloneOne trial key{who}\n"
        f"Open it in CloneOne (Help > Trial Key…) by {terms.activate_by.isoformat()}.\n\n"
        f"{key_text}\n"
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Make CloneOne trial keys.")
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("init", help="create the signing key pair")
    first.add_argument("--private-key", type=Path, required=True)
    first.add_argument("--replace", action="store_true", help="replace the app's public key")
    one = commands.add_parser("make", help="make one trial key")
    one.add_argument("--private-key", type=Path, required=True)
    one.add_argument("--name", default="", help="shown in the app's status bar")
    one.add_argument("--issued", type=date.fromisoformat, help="YYYY-MM-DD (default: today)")
    one.add_argument("--activate-days", type=int, default=DEFAULT_ACTIVATE_DAYS)
    one.add_argument("--days", type=int, default=DEFAULT_DAYS)
    one.add_argument("--out", type=Path, help=f"also write a {KEY_FILE_SUFFIX} file")
    short = commands.add_parser("code", help="file a short code in the app")
    short.add_argument("--private-key", type=Path, required=True)
    short.add_argument("--code", required=True, help="e.g. XXXX-XXXX-XXXX-XXXX")
    short.add_argument("--name", default="", help="shown in the app's status bar")
    short.add_argument("--issued", type=date.fromisoformat, help="YYYY-MM-DD (default: today)")
    short.add_argument("--activate-days", type=int, default=DEFAULT_ACTIVATE_DAYS)
    short.add_argument("--days", type=int, default=DEFAULT_DAYS)
    args = parser.parse_args(argv)
    try:
        if args.command == "init":
            init(args.private_key, replace=args.replace)
            print(f"Private key: {args.private_key.expanduser()} (keep a backup; never share)")
            print(f"Public key for the app: {PUBLIC_KEY_FILE}")
            return 0
        if args.command == "code":
            terms = add_code(
                args.private_key,
                args.code,
                name=args.name,
                issued=args.issued,
                activate_days=args.activate_days,
                days=args.days,
            )
            print(
                f"Code filed in {CODES_FILE}. New Macs can start with it until "
                f"{terms.activate_by}; each gets {terms.days} days from its first opening, "
                f"never past {terms.hard_end}. Build the app so the code travels with it."
            )
            return 0
        key_text, terms = make(
            args.private_key,
            name=args.name,
            issued=args.issued,
            activate_days=args.activate_days,
            days=args.days,
        )
    except ToolError as problem:
        print(problem, file=sys.stderr)
        return 1
    print(key_text)
    print(
        f"\nOpen by {terms.activate_by}; lasts {terms.days} days from first opening; "
        f"never after {terms.hard_end}.",
        file=sys.stderr,
    )
    if args.out:
        out = (
            args.out
            if args.out.suffix == KEY_FILE_SUFFIX
            else args.out.with_suffix(KEY_FILE_SUFFIX)
        )
        out.write_text(key_file_text(key_text, terms), encoding="utf-8")
        print(f"Written to {out}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
