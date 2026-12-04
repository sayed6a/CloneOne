"""What a trial key holds, how it is written down, and how it is checked.

A key is two parts joined by a dot after the ``CLONEONE-TRIAL-`` prefix: the
terms, as compact JSON in URL-safe base64, and an Ed25519 signature of exactly
those bytes. Line breaks and spaces are ignored, so a key that an email client
wrapped still reads.

A word that follows the key (a sign-off in an email) is never read as part of
it, because the signature's length is fixed.

Dates are calendar days in UTC. A key may be first opened until the end of its
``activate_by`` day and never works after the end of its ``hard_end`` day.
"""

from __future__ import annotations

import base64
import binascii
import hashlib
import json
import re
from dataclasses import dataclass
from datetime import UTC, date, datetime, time, timedelta
from pathlib import Path

from cloneone.licensing import ed25519

PREFIX = "CLONEONE-TRIAL-"
FORMAT_VERSION = 1
KEY_FILE_SUFFIX = ".cloneonekey"
PUBLIC_KEY_FILE = Path(__file__).resolve().parents[1] / "data" / "trial_public_key.json"
CODES_FILE = Path(__file__).resolve().parents[1] / "data" / "trial_codes.json"
# A short code is letters and digits; dashes and spaces between groups are ignored.
CODE_LENGTH = range(12, 33)
# The signature is always 64 bytes: 86 characters of unpadded base64. Stopping
# there keeps a word written straight after a wrapped key out of the key.
_SIGNATURE_CHARS = 86
_KEY_PATTERN = re.compile(rf"CLONEONE-TRIAL-[A-Za-z0-9_\-]+\.[A-Za-z0-9_\-]{{{_SIGNATURE_CHARS}}}")


class KeyRejected(ValueError):
    """A key that cannot be used; the message says why, in words for the person at the Mac."""


@dataclass(frozen=True)
class TrialTerms:
    key_id: str
    issued: date
    activate_by: date
    hard_end: date
    days: int
    name: str = ""

    @property
    def activate_by_instant(self) -> datetime:
        return end_of_day(self.activate_by)

    @property
    def hard_end_instant(self) -> datetime:
        return end_of_day(self.hard_end)

    def to_payload(self) -> bytes:
        data = {
            "v": FORMAT_VERSION,
            "id": self.key_id,
            "issued": self.issued.isoformat(),
            "activate_by": self.activate_by.isoformat(),
            "hard_end": self.hard_end.isoformat(),
            "days": self.days,
        }
        if self.name:
            data["name"] = self.name
        return json.dumps(data, sort_keys=True, separators=(",", ":")).encode("utf-8")

    @classmethod
    def from_payload(cls, payload: bytes) -> TrialTerms:
        try:
            data = json.loads(payload.decode("utf-8"))
            if data.get("v") != FORMAT_VERSION:
                raise KeyRejected("This key is for a different version of CloneOne.")
            terms = cls(
                key_id=str(data["id"]),
                issued=date.fromisoformat(data["issued"]),
                activate_by=date.fromisoformat(data["activate_by"]),
                hard_end=date.fromisoformat(data["hard_end"]),
                days=int(data["days"]),
                name=str(data.get("name", "")),
            )
        except KeyRejected:
            raise
        except (ValueError, KeyError, TypeError, AttributeError, UnicodeDecodeError):
            raise KeyRejected("This is not a CloneOne trial key.") from None
        if (
            not terms.key_id
            or terms.days <= 0
            or not (terms.issued <= terms.activate_by <= terms.hard_end)
        ):
            raise KeyRejected("This is not a CloneOne trial key.")
        return terms


def end_of_day(day: date) -> datetime:
    """The first instant after ``day`` ends, in UTC."""
    return datetime.combine(day + timedelta(days=1), time.min, tzinfo=UTC)


def _encode(data: bytes) -> str:
    return base64.urlsafe_b64encode(data).decode("ascii").rstrip("=")


def _decode(text: str) -> bytes:
    return base64.urlsafe_b64decode(text + "=" * (-len(text) % 4))


def make_key(seed: bytes, terms: TrialTerms) -> str:
    """Sign ``terms`` with the owner's private key; only the key tool calls this."""
    payload = terms.to_payload()
    return f"{PREFIX}{_encode(payload)}.{_encode(ed25519.sign(seed, payload))}"


def find_key_text(text: str) -> str | None:
    """The key inside pasted text or a key file, with wrapping removed; None if there is none."""
    match = _KEY_PATTERN.search(re.sub(r"\s+", "", text or ""))
    return match.group(0) if match else None


def read_key(text: str, public_key: bytes) -> tuple[str, TrialTerms]:
    """Check a key's signature and return ``(key_text, terms)``.

    Raises KeyRejected when the text holds no key, or the key was edited or was
    not signed by the owner.
    """
    key_text = find_key_text(text)
    if key_text is None:
        raise KeyRejected("No CloneOne trial key was found in what was entered.")
    encoded_payload, encoded_signature = key_text[len(PREFIX) :].split(".", 1)
    try:
        payload = _decode(encoded_payload)
        signature = _decode(encoded_signature)
    except (binascii.Error, ValueError):
        raise KeyRejected("This key is incomplete. Copy all of it and try again.") from None
    if not ed25519.verify(public_key, payload, signature):
        raise KeyRejected(
            "This key is not valid. It may be incomplete or changed; copy all of it and try again."
        )
    return key_text, TrialTerms.from_payload(payload)


def load_public_key(path: Path | None = None) -> bytes | None:
    """The public half of the owner's signing key, carried in the app; None if absent."""
    try:
        data = json.loads(Path(path or PUBLIC_KEY_FILE).read_text(encoding="utf-8"))
        public = bytes.fromhex(data["ed25519"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    return public if len(public) == ed25519.PUBLIC_KEY_SIZE else None


# -- short codes ----------------------------------------------------------------
#
# A short code (such as XXXX-XXXX-XXXX-XXXX) is too short to carry a signature,
# so the app carries, for each code, a one-way hash of it and the full signed
# key it stands for. Typing the code finds that key, which is then checked like
# any other. The code itself is written nowhere in the app.


def normalize_code(text: str) -> str | None:
    """The code in ``text`` in capitals without separators, or None if it is not one."""
    compact = re.sub(r"[\s\-_.]+", "", text or "").upper()
    if len(compact) in CODE_LENGTH and compact.isascii() and compact.isalnum():
        return compact
    return None


def code_hash(code: str) -> str:
    return hashlib.sha256(f"cloneone-trial-code:{code}".encode()).hexdigest()


def load_codes(path: Path | None = None) -> dict[str, str]:
    """``{hash of a code: the signed key it stands for}``; empty when there are none."""
    try:
        data = json.loads(Path(path or CODES_FILE).read_text(encoding="utf-8"))
        codes = data["codes"]
    except (OSError, ValueError, KeyError, TypeError):
        return {}
    if not isinstance(codes, dict):
        return {}
    return {str(k): str(v) for k, v in codes.items() if isinstance(v, str)}


def resolve_key_text(text: str, codes: dict[str, str]) -> str:
    """The signed key that ``text`` is or stands for. Raises KeyRejected if neither."""
    if find_key_text(text) is not None:
        return text
    code = normalize_code(text)
    if code is not None and code_hash(code) in codes:
        return codes[code_hash(code)]
    raise KeyRejected("This trial key is not recognised. Check it and try again.")
