import os
import signal
import stat
import subprocess
import sys
import time
import urllib.parse

import pytest

from cloneone import desktop_bridge as bridge
from cloneone.desktop import engine_entry
from cloneone.desktop.engine import (
    APPLICATION,
    EngineConfig,
    EngineError,
    EngineProcess,
    engine_command,
    engine_env,
    free_port,
)


@pytest.fixture
def config(tmp_path):
    return EngineConfig(
        library_root=tmp_path / "Lib", token="tok-123", log_path=tmp_path / "logs" / "engine.log"
    )


def _flag(command, name):
    return command[command.index(name) + 1]


def test_free_port_is_usable():
    port = free_port()
    assert 1024 < port < 65536


def test_command_binds_localhost_and_disables_stats(config):
    command = engine_command(config, 8601)
    assert command[:3] == [config.python, "-m", "cloneone.desktop.engine_entry"]
    assert APPLICATION.name == "application.py" and APPLICATION.is_file()
    assert _flag(command, "--server.address") == "127.0.0.1"
    assert _flag(command, "--server.port") == "8601"
    assert _flag(command, "--server.headless") == "true"
    assert _flag(command, "--browser.gatherUsageStats") == "false"
    assert _flag(command, "--server.fileWatcherType") == "none"
    assert _flag(command, "--client.toolbarMode") == "minimal"
    assert _flag(command, "--global.developmentMode") == "false"


def test_frozen_command_uses_engine_flag(config):
    frozen = EngineConfig(**{**config.__dict__, "frozen": True, "python": "/Apps/CloneOne"})
    command = engine_command(frozen, 8601)
    assert command[:2] == ["/Apps/CloneOne", "--engine"]
    assert "streamlit" not in command and "run" not in command
    assert _flag(command, "--server.port") == "8601"


def test_env_names_the_parent_app(config):
    assert engine_env(config, {})["CLONEONE_PARENT_PID"] == str(os.getpid())


def test_engine_exits_when_the_app_that_started_it_dies(config, library, tmp_path):
    """If CloneOne itself crashes, its engine must not keep running."""
    script = tmp_path / "parent.py"
    script.write_text(
        "import os, sys\n"
        "from pathlib import Path\n"
        "from cloneone.desktop.engine import EngineConfig, EngineProcess\n"
        f"engine = EngineProcess(EngineConfig(library_root=Path({str(library.root)!r}),"
        f" token='t', log_path=Path({str(tmp_path / 'engine.log')!r})))\n"
        "engine.start()\n"
        "engine.wait_ready(timeout=90)\n"
        "print(engine._process.pid, flush=True)\n"
        "os._exit(0)\n"
    )
    result = subprocess.run(
        [sys.executable, str(script)], capture_output=True, text=True, timeout=120
    )
    engine_pid = int(result.stdout.strip())
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline:
        try:
            os.kill(engine_pid, 0)
        except ProcessLookupError:
            return
        time.sleep(0.25)
    os.kill(engine_pid, signal.SIGKILL)
    pytest.fail("The engine kept running after the app that started it was gone.")


def test_env_sets_desktop_token_and_root(config):
    env = engine_env(config, {"PATH": "/usr/bin", bridge.ENV_DESKTOP: "0"})
    assert env["PATH"] == "/usr/bin"
    assert env[bridge.ENV_DESKTOP] == "1"
    assert env[bridge.ENV_TOKEN] == "tok-123"
    assert env[bridge.ENV_ROOT] == str(config.library_root)


def test_url_has_token_and_item_but_no_path(config):
    engine = EngineProcess(config)
    engine.port = 8601
    url = engine.url_for("primer-design", "item42")
    parsed = urllib.parse.urlparse(url)
    assert (parsed.scheme, parsed.netloc, parsed.path) == (
        "http",
        "127.0.0.1:8601",
        "/primer-design",
    )
    assert urllib.parse.parse_qs(parsed.query) == {"token": ["tok-123"], "item": ["item42"]}
    assert str(config.library_root) not in url
    assert "item" not in urllib.parse.parse_qs(
        urllib.parse.urlparse(engine.url_for("orf-finder")).query
    )


def test_wait_ready_raises_with_log_path_when_engine_exits(config, tmp_path):
    fake = tmp_path / "fake-python"
    fake.write_text("#!/bin/sh\necho engine boom >&2\nexit 1\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    engine = EngineProcess(EngineConfig(**{**config.__dict__, "python": str(fake)}))
    engine.start()
    with pytest.raises(EngineError) as raised:
        engine.wait_ready(timeout=10)
    assert str(config.log_path) in str(raised.value)
    assert "engine boom" in config.log_path.read_text()
    assert not engine.is_running()
    engine.stop()


def test_ensure_running_restarts_only_once(config, tmp_path):
    fake = tmp_path / "fake-python"
    fake.write_text("#!/bin/sh\nexit 1\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    engine = EngineProcess(EngineConfig(**{**config.__dict__, "python": str(fake)}))
    engine.start()
    engine._process.wait()
    with pytest.raises(EngineError):
        engine.ensure_running()
    with pytest.raises(EngineError) as raised:
        engine.ensure_running()
    assert "stopped again" in str(raised.value)


def test_restart_allows_a_fresh_start_after_user_retry(config, tmp_path):
    fake = tmp_path / "fake-python"
    fake.write_text("#!/bin/sh\nexit 1\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    engine = EngineProcess(EngineConfig(**{**config.__dict__, "python": str(fake)}))
    engine.start()
    engine._process.wait()
    with pytest.raises(EngineError):
        engine.ensure_running()
    with pytest.raises(EngineError) as raised:
        engine.restart(timeout=5)
    assert "stopped while starting" in str(raised.value)
    assert engine.ready is False


def test_engine_entry_runs_streamlit_with_application(monkeypatch):
    calls = []

    def fake_main():
        calls.append(list(sys.argv))
        raise SystemExit(0)

    monkeypatch.setattr("streamlit.web.cli.main", fake_main)
    assert engine_entry.run_engine(["--server.port", "1"]) == 0
    assert calls == [["streamlit", "run", str(APPLICATION), "--server.port", "1"]]


def test_start_stop_real_engine(config, library):
    real = EngineConfig(**{**config.__dict__, "library_root": library.root})
    engine = EngineProcess(real)
    engine.start()
    assert engine.ready is False
    try:
        engine.wait_ready(timeout=90)
        assert engine.is_running() and engine.ready
    finally:
        engine.stop()
    assert not engine.is_running() and not engine.ready
    pid = engine._process.pid
    with pytest.raises(ProcessLookupError):
        os.kill(pid, 0)
