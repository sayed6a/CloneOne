"""One editor at a time for a library, for example on a shared lab drive."""

from __future__ import annotations

import getpass
import json
import os
import socket
import time
import uuid
from dataclasses import dataclass
from pathlib import Path

from cloneone.desktop.library_index import INDEX_DIR

STALE_AFTER_SECONDS = 120
LOCK_FILE = "lock"


@dataclass(frozen=True)
class LockState:
    read_only: bool
    holder: str


def _process_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError:
        return False
    return True


class LibraryLock:
    """``<root>/.cloneone/lock`` names who has the library open and when they were last seen."""

    def __init__(
        self,
        root: Path,
        *,
        user: str | None = None,
        host: str | None = None,
        pid: int | None = None,
    ):
        self.path = Path(root) / INDEX_DIR / LOCK_FILE
        self.user = user or getpass.getuser()
        self.host = host or socket.gethostname()
        self.pid = pid if pid is not None else os.getpid()
        self._token = uuid.uuid4().hex
        self._held = False

    def _read(self) -> dict | None:
        try:
            return json.loads(self.path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None

    def _write(self, now: float) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        data = {
            "user": self.user,
            "host": self.host,
            "pid": self.pid,
            "token": self._token,
            "heartbeat": now,
        }
        temporary = self.path.with_suffix(".tmp")
        temporary.write_text(json.dumps(data), encoding="utf-8")
        temporary.replace(self.path)

    def _is_ours(self, data: dict) -> bool:
        return data.get("token") == self._token

    def _stale(self, data: dict, now: float) -> bool:
        try:
            heartbeat = float(data.get("heartbeat", 0))
        except (TypeError, ValueError):
            return True
        if now - heartbeat > STALE_AFTER_SECONDS:
            return True
        if data.get("host") == self.host:
            try:
                return not _process_alive(int(data.get("pid")))
            except (TypeError, ValueError):
                return True
        return False

    def acquire(self, now: float | None = None) -> LockState:
        now = time.time() if now is None else now
        existing = self._read()
        if existing and not self._is_ours(existing) and not self._stale(existing, now):
            holder = f"{existing.get('user', 'someone')} on {existing.get('host', 'another Mac')}"
            return LockState(read_only=True, holder=holder)
        self._write(now)
        self._held = True
        return LockState(read_only=False, holder="")

    def heartbeat(self, now: float | None = None) -> None:
        if not self._held:
            return
        try:
            self._write(time.time() if now is None else now)
        except OSError:
            pass  # the library's drive is away; the next heartbeat tries again

    def release(self) -> None:
        existing = self._read()
        if self._held and existing and self._is_ours(existing):
            self.path.unlink(missing_ok=True)
        self._held = False
