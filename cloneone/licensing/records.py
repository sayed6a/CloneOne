"""When a trial key was first opened on this Mac, kept in several places.

Each place holds, for each key, the first time it was opened and the latest
time the app has seen. When they are read back, the earliest first opening and
the latest time seen win, and every place is written again — so a trial only
starts over if every copy is found and deleted, and moving the clock back is
noticed. A place that cannot be read or written (a locked Keychain, a library
open read-only) is passed over; the others still count.

Records are filed under a one-way hash of the key's id, never the key itself.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path


class StoreUnavailable(Exception):
    """This place cannot be read or written just now."""


@dataclass(frozen=True)
class Record:
    first_open: datetime | None = None
    latest_seen: datetime | None = None

    def merge(self, other: Record | None) -> Record:
        if other is None:
            return self
        firsts = [t for t in (self.first_open, other.first_open) if t is not None]
        seens = [t for t in (self.latest_seen, other.latest_seen, *firsts) if t is not None]
        return Record(min(firsts) if firsts else None, max(seens) if seens else None)

    def to_text(self) -> str:
        return json.dumps(
            {
                "first_open": self.first_open.isoformat() if self.first_open else None,
                "latest_seen": self.latest_seen.isoformat() if self.latest_seen else None,
            },
            sort_keys=True,
            separators=(",", ":"),
        )

    @classmethod
    def from_text(cls, text: str) -> Record | None:
        """A record, or None for text that is not one (an edited or damaged copy)."""
        try:
            data = json.loads(text)
            return cls(_instant(data.get("first_open")), _instant(data.get("latest_seen")))
        except (ValueError, TypeError, AttributeError):
            return None


def _instant(value) -> datetime | None:
    if value is None:
        return None
    moment = datetime.fromisoformat(value)
    if moment.tzinfo is None:
        raise ValueError("a time without a zone")
    return moment.astimezone(UTC)


def slot_for(key_id: str) -> str:
    return "t" + hashlib.sha256(f"cloneone-trial:{key_id}".encode()).hexdigest()[:32]


# -- the places ------------------------------------------------------------

Runner = Callable[[list[str]], tuple[int, str]]


def run_command(args: list[str]) -> tuple[int, str]:
    try:
        done = subprocess.run(args, capture_output=True, text=True, encoding="utf-8", timeout=5, check=False)
    except (OSError, subprocess.SubprocessError) as exc:
        raise StoreUnavailable(str(exc)) from exc
    return done.returncode, done.stdout


class JsonFileStore:
    """A JSON file of records; the file and its folder are made when first written."""

    def __init__(self, path: Path):
        self.path = Path(path)

    def _all(self) -> dict:
        try:
            data = json.loads(self.path.read_text(encoding="utf-8"))
        except FileNotFoundError:
            return {}
        except (OSError, ValueError) as exc:
            raise StoreUnavailable(str(exc)) from exc
        return data if isinstance(data, dict) else {}

    def read(self, slot: str) -> Record | None:
        text = self._all().get("records", {}).get(slot)
        return Record.from_text(text) if isinstance(text, str) else None

    def write(self, slot: str, record: Record) -> None:
        try:
            data = self._all()
        except StoreUnavailable:
            data = {}  # a damaged file is replaced
        records = data.get("records") if isinstance(data.get("records"), dict) else {}
        records[slot] = record.to_text()
        data["records"] = records
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            temporary = self.path.with_suffix(".tmp")
            temporary.write_text(json.dumps(data, indent=2), encoding="utf-8")
            temporary.replace(self.path)
        except OSError as exc:
            raise StoreUnavailable(str(exc)) from exc


class KeychainStore:
    """Generic passwords in the login Keychain, through the ``security`` tool."""

    NOT_FOUND = 44

    def __init__(self, service: str, run: Runner = run_command):
        self.service = service
        self._run = run

    def read(self, slot: str) -> Record | None:
        code, out = self._run(
            ["security", "find-generic-password", "-s", self.service, "-a", slot, "-w"]
        )
        if code == self.NOT_FOUND:
            return None
        if code != 0:
            raise StoreUnavailable(f"security exited with {code}")
        return Record.from_text(out.strip())

    def write(self, slot: str, record: Record) -> None:
        code, _out = self._run(
            ["security", "add-generic-password", "-U", "-s", self.service, "-a", slot,
             "-l", "CloneOne", "-w", record.to_text()]
        )  # fmt: skip
        if code != 0:
            raise StoreUnavailable(f"security exited with {code}")


class DefaultsStore:
    """Values in the macOS preferences system, through the ``defaults`` tool."""

    def __init__(self, domain: str, run: Runner = run_command):
        self.domain = domain
        self._run = run

    def read(self, slot: str) -> Record | None:
        code, out = self._run(["defaults", "read", self.domain, slot])
        if code != 0:
            return None  # ``defaults`` gives 1 both for a missing domain and a missing value
        return Record.from_text(out.strip())

    def write(self, slot: str, record: Record) -> None:
        code, _out = self._run(
            ["defaults", "write", self.domain, slot, "-string", record.to_text()]
        )
        if code != 0:
            raise StoreUnavailable(f"defaults exited with {code}")


class RecordBook:
    """All the places together: read the combined record, write it back everywhere."""

    def __init__(self, stores: Iterable):
        self.stores = list(stores)

    def read(self, slot: str) -> Record:
        combined = Record()
        for store in self.stores:
            try:
                combined = combined.merge(store.read(slot))
            except StoreUnavailable:
                continue
        return combined

    def write(self, slot: str, record: Record) -> Record:
        """Merge ``record`` into what is kept and write the result to every place."""
        combined = self.read(slot).merge(record)
        for store in self.stores:
            try:
                store.write(slot, combined)
            except StoreUnavailable:
                continue
        return combined
