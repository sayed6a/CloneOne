"""Start, check and stop the local CloneOne tool engine (CloneOne's Streamlit app).

The engine listens only on 127.0.0.1 and serves pages only to the Mac app,
which knows this launch's secret token. No Qt here, so it can be tested alone.
"""

from __future__ import annotations

import os
import signal
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

import cloneone
from cloneone.desktop_bridge import ENV_DESKTOP, ENV_ROOT, ENV_TOKEN

APPLICATION = Path(cloneone.__file__).resolve().parent / "ui" / "application.py"
ENV_PARENT_PID = "CLONEONE_PARENT_PID"


class EngineError(RuntimeError):
    """The tool engine could not start or stopped; the message names the log file."""


@dataclass(frozen=True)
class EngineConfig:
    library_root: Path
    token: str
    log_path: Path
    python: str = field(default_factory=lambda: sys.executable)
    frozen: bool = False


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as probe:
        probe.bind(("127.0.0.1", 0))
        return probe.getsockname()[1]


def _streamlit_flags(port: int) -> list[str]:
    return [
        "--server.address", "127.0.0.1",
        "--server.port", str(port),
        "--server.headless", "true",
        "--browser.gatherUsageStats", "false",
        "--server.fileWatcherType", "none",
        "--client.toolbarMode", "minimal",
        "--global.developmentMode", "false",
        "--theme.base", "light",
        "--theme.primaryColor", "#145DA0",
    ]  # fmt: skip


def engine_command(config: EngineConfig, port: int) -> list[str]:
    """The engine runs through engine_entry, which also stops it if CloneOne dies."""
    if config.frozen:
        return [config.python, "--engine", *_streamlit_flags(port)]
    return [config.python, "-m", "cloneone.desktop.engine_entry", *_streamlit_flags(port)]


def engine_env(config: EngineConfig, base: Mapping[str, str]) -> dict[str, str]:
    env = dict(base)
    env[ENV_DESKTOP] = "1"
    env[ENV_TOKEN] = config.token
    env[ENV_ROOT] = str(config.library_root)
    env[ENV_PARENT_PID] = str(os.getpid())
    env["PYTHONUNBUFFERED"] = "1"
    return env


# Health checks go straight to 127.0.0.1, never through a proxy.
_LOCAL = urllib.request.build_opener(urllib.request.ProxyHandler({}))


class EngineProcess:
    def __init__(self, config: EngineConfig):
        self.config = config
        self.port: int | None = None
        self.ready = False
        self._process: subprocess.Popen | None = None
        self._log = None
        self._restarted = False

    def start(self) -> int:
        self.ready = False
        self.config.log_path.parent.mkdir(parents=True, exist_ok=True)
        self._log = self.config.log_path.open("ab")
        self.port = free_port()
        self._process = subprocess.Popen(
            engine_command(self.config, self.port),
            stdout=self._log,
            stderr=subprocess.STDOUT,
            stdin=subprocess.DEVNULL,
            env=engine_env(self.config, os.environ),
            start_new_session=True,
        )
        return self.port

    def _failure(self, what: str) -> EngineError:
        return EngineError(f"CloneOne's tool engine {what}. Details are in {self.config.log_path}.")

    def wait_ready(self, timeout: float = 60.0) -> None:
        deadline = time.monotonic() + timeout
        url = f"http://127.0.0.1:{self.port}/_stcore/health"
        while time.monotonic() < deadline:
            if self._process is None or self._process.poll() is not None:
                raise self._failure("stopped while starting")
            try:
                with _LOCAL.open(url, timeout=1) as response:
                    if response.status == 200:
                        self.ready = True
                        return
            except (urllib.error.URLError, ConnectionError, TimeoutError):
                pass
            time.sleep(0.25)
        raise self._failure(f"did not start within {int(timeout)} seconds")

    def url_for(self, route: str, item_id: str | None = None) -> str:
        query = {"token": self.config.token}
        if item_id:
            query["item"] = item_id
        return f"http://127.0.0.1:{self.port}/{route}?{urllib.parse.urlencode(query)}"

    def is_running(self) -> bool:
        return self._process is not None and self._process.poll() is None

    def ensure_running(self) -> None:
        """Restart a stopped engine once per launch; a second stop is reported."""
        if self.is_running():
            return
        if self._restarted:
            raise self._failure("stopped again")
        self._restarted = True
        self.stop()
        self.start()
        self.wait_ready()

    def restart(self, timeout: float = 60.0) -> None:
        """A fresh start the user asked for with Retry."""
        self.stop()
        self.start()
        self.wait_ready(timeout)

    def stop(self, timeout: float = 5.0) -> None:
        self.ready = False
        process = self._process
        if process is not None and process.poll() is None:
            try:
                os.killpg(process.pid, signal.SIGTERM)
            except (ProcessLookupError, PermissionError):
                process.terminate()
            try:
                process.wait(timeout)
            except subprocess.TimeoutExpired:
                try:
                    os.killpg(process.pid, signal.SIGKILL)
                except (ProcessLookupError, PermissionError):
                    process.kill()
                process.wait(timeout)
        if self._log is not None:
            self._log.close()
            self._log = None
