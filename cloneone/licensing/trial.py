"""Where a trial stands: how long is left, or why it cannot run.

The year starts the first time a key is opened on this Mac and ends after the
key's number of days, or at the key's hard end if that comes first. A key that
was never opened may be opened until its activate-by day.

Without a server, the clock is the weak point, so it is checked three ways:
against the latest time the app has seen (kept with the records, and moved on
while the app runs even if the clock is changed underneath it), against the
day the key was issued, and against the library index, which the app writes
to as it is used.
"""

from __future__ import annotations

import math
import time
from collections.abc import Callable, Iterable
from dataclasses import dataclass, replace
from datetime import UTC, datetime, timedelta
from enum import Enum
from pathlib import Path

from cloneone.desktop import host
from cloneone.licensing.keys import KeyRejected, TrialTerms, read_key, resolve_key_text
from cloneone.licensing.records import Record, RecordBook, slot_for

# A clock may be corrected by a few seconds; turning it back further is noticed.
CLOCK_SLACK = timedelta(minutes=15)
# A library can be shared with another Mac whose clock differs a little.
LIBRARY_SLACK = timedelta(days=1)
WARN_DAYS = 30
URGENT_DAYS = 7


class State(Enum):
    OFF = "off"  # no public key: a developer copy run from source
    DAMAGED = "damaged"  # a built app without its public key
    NO_KEY = "no_key"
    INVALID = "invalid"
    TOO_LATE = "too_late"  # never opened before its activate-by day
    CLOCK_WRONG = "clock_wrong"
    ACTIVE = "active"
    EXPIRED = "expired"


@dataclass(frozen=True)
class TrialStatus:
    state: State
    terms: TrialTerms | None = None
    ends: datetime | None = None
    remaining: timedelta | None = None
    message: str = ""

    @property
    def tools_allowed(self) -> bool:
        return self.state in (State.OFF, State.ACTIVE)

    @property
    def days_left(self) -> int:
        if self.remaining is None:
            return 0
        return max(0, math.ceil(self.remaining / timedelta(days=1)))

    @property
    def level(self) -> str:
        """How loudly the status bar shows it: quiet, warn, urgent or stopped."""
        if self.state is State.OFF:
            return "off"
        if self.state is not State.ACTIVE:
            return "stopped"
        if self.days_left <= URGENT_DAYS:
            return "urgent"
        if self.days_left <= WARN_DAYS:
            return "warn"
        return "quiet"

    def as_of(self, now: datetime) -> TrialStatus | None:
        """The same trial a little later, without asking the records again.

        None once the end has passed: then the trial has to be checked afresh.
        """
        if self.state is not State.ACTIVE or self.ends is None:
            return self
        if now >= self.ends:
            return None
        return replace(self, remaining=self.ends - now)

    def short_text(self) -> str:
        """The few words in the status bar."""
        if self.state is State.ACTIVE:
            left = self.remaining or timedelta(0)
            if left < timedelta(days=2):
                hours = max(1, math.ceil(left / timedelta(hours=1)))
                amount = f"{hours} hour{'s' if hours != 1 else ''} left"
            else:
                amount = f"{self.days_left} days left"
            name = self.terms.name if self.terms else ""
            return " · ".join(part for part in ("Trial", name, amount) if part)
        return {
            State.OFF: "",
            State.DAMAGED: "Reinstall CloneOne",
            State.NO_KEY: "Enter trial key",
            State.INVALID: "Trial key not valid",
            State.TOO_LATE: "Trial key unused in time",
            State.CLOCK_WRONG: f"Check this {host.COMPUTER}'s clock",
            State.EXPIRED: "Trial ended",
        }[self.state]


def _format_day(moment: datetime) -> str:
    local = moment.astimezone()
    return f"{local.day} {local:%B %Y}"


class Trial:
    """The trial on this Mac. Holds no Qt; the window asks it and shows the answer."""

    def __init__(
        self,
        *,
        public_key: bytes | None,
        key_path: Path,
        book: RecordBook,
        breadcrumbs: Iterable[Path] = (),
        codes: dict[str, str] | None = None,
        damaged: bool = False,
        now: Callable[[], datetime] | None = None,
        monotonic: Callable[[], float] = time.monotonic,
    ):
        self.public_key = public_key
        self.key_path = Path(key_path)
        self.book = book
        self.breadcrumbs = [Path(p) for p in breadcrumbs]
        self.codes = dict(codes or {})
        self.damaged = damaged
        self._now = now or (lambda: datetime.now(UTC))
        self._monotonic = monotonic
        # Time keeps moving while the app is open, whatever the clock is set to.
        self._session_wall = self._now()
        self._session_mono = monotonic()
        self._key: tuple[str, TrialTerms] | None = None
        self._key_problem = ""

    # -- the key on this Mac -------------------------------------------------

    def _load_key(self) -> tuple[str, TrialTerms] | None:
        if self._key is not None:
            return self._key
        try:
            text = self.key_path.read_text(encoding="utf-8")
        except OSError:
            return None
        try:
            self._key = read_key(text, self.public_key)
        except KeyRejected as problem:
            self._key_problem = str(problem)
            return None
        return self._key

    def _save_key(self, key_text: str) -> None:
        self.key_path.parent.mkdir(parents=True, exist_ok=True)
        temporary = self.key_path.with_suffix(".tmp")
        temporary.write_text(key_text + "\n", encoding="utf-8")
        temporary.replace(self.key_path)

    # -- the clock -----------------------------------------------------------

    def _clock_problem(self, now: datetime, record: Record, terms: TrialTerms) -> bool:
        if record.latest_seen is not None and now < record.latest_seen - CLOCK_SLACK:
            return True
        if now < datetime.combine(terms.issued, datetime.min.time(), tzinfo=UTC) - timedelta(
            days=1
        ):
            return True
        for path in self.breadcrumbs:
            try:
                modified = datetime.fromtimestamp(path.stat().st_mtime, UTC)
            except OSError:
                continue
            if modified > now + LIBRARY_SLACK:
                return True
        return False

    @staticmethod
    def _ends(first_open: datetime, terms: TrialTerms) -> datetime:
        return min(first_open + timedelta(days=terms.days), terms.hard_end_instant)

    # -- what the window asks ------------------------------------------------

    def now(self) -> datetime:
        return self._now()

    def status(self) -> TrialStatus:
        if self.damaged:
            return TrialStatus(
                State.DAMAGED,
                message="This copy of CloneOne is incomplete. Download and install it again.",
            )
        if self.public_key is None:
            return TrialStatus(State.OFF)
        loaded = self._load_key()
        if loaded is None:
            if self.key_path.exists() and self._key_problem:
                return TrialStatus(State.INVALID, message=self._key_problem)
            return TrialStatus(
                State.NO_KEY, message="Enter your CloneOne trial key to use the tools."
            )
        _text, terms = loaded
        now = self._now()
        slot = slot_for(terms.key_id)
        record = self.book.read(slot)
        if self._clock_problem(now, record, terms):
            return TrialStatus(
                State.CLOCK_WRONG,
                terms,
                message=(
                    f"This {host.COMPUTER}'s clock is set earlier than CloneOne has already seen. "
                    f"Set the date and time automatically in {host.DATE_TIME_SETTINGS}, "
                    "then reopen CloneOne."
                ),
            )
        if record.first_open is None:
            # The key is here but its first opening is not: the records were removed.
            # It may start again only within its activate-by window.
            if now >= terms.activate_by_instant:
                return self._too_late(terms)
            record = self.book.write(slot, Record(now, now))
        ends = self._ends(record.first_open, terms)
        if now >= ends:
            return TrialStatus(
                State.EXPIRED,
                terms,
                ends,
                timedelta(0),
                message=(
                    f"Your CloneOne trial ended on {_format_day(ends)}. Your library is "
                    "untouched: you can still open, view and export everything."
                ),
            )
        return TrialStatus(
            State.ACTIVE,
            terms,
            ends,
            ends - now,
            message=f"Your CloneOne trial runs until {_format_day(ends)}.",
        )

    @staticmethod
    def _too_late(terms: TrialTerms) -> TrialStatus:
        return TrialStatus(
            State.TOO_LATE,
            terms,
            message=(
                f"This key had to be used for the first time by "
                f"{_format_day(terms.activate_by_instant - timedelta(seconds=1))}. "
                "Ask for a new key."
            ),
        )

    def activate(self, text: str) -> TrialStatus:
        """Use the key in ``text`` on this Mac. Raises KeyRejected with the reason."""
        if self.damaged or self.public_key is None:
            raise KeyRejected("This copy of CloneOne cannot check keys. Install it again.")
        # A short code is exchanged for the signed key it stands for; the signed
        # key is what is kept, so it still works if a later app drops the code.
        key_text, terms = read_key(resolve_key_text(text, self.codes), self.public_key)
        now = self._now()
        slot = slot_for(terms.key_id)
        record = self.book.read(slot)
        if self._clock_problem(now, record, terms):
            raise KeyRejected(
                f"This {host.COMPUTER}'s clock looks wrong. Set the date and time "
                f"automatically in {host.DATE_TIME_SETTINGS}, then try again."
            )
        if record.first_open is None:
            if now >= terms.activate_by_instant:
                raise KeyRejected(self._too_late(terms).message)
        elif now >= self._ends(record.first_open, terms):
            raise KeyRejected(
                f"This key's trial year has already been used on {host.THIS_COMPUTER}."
            )
        self._save_key(key_text)
        self._key, self._key_problem = (key_text, terms), ""
        # Written every time, so a place whose copy was deleted gets it back.
        self.book.write(slot, Record(now if record.first_open is None else None, now))
        return self.status()

    def touch(self) -> None:
        """Note how far time has come; called at launch and while the app is open."""
        loaded = self._load_key() if self.public_key is not None else None
        if loaded is None:
            return
        elapsed = timedelta(seconds=max(0.0, self._monotonic() - self._session_mono))
        seen = max(self._now(), self._session_wall + elapsed)
        self.book.write(slot_for(loaded[1].key_id), Record(None, seen))
