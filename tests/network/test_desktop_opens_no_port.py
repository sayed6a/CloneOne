"""Does the desktop application open a port, or reach out, when it starts?

CloneOne for Mac claims to be a plain desktop program: no server, no listening
port, the science done in the process the person launched. That claim is one
of the strongest things the project says about itself, and until this file
existed it rested entirely on reading the code -- the finding recorded as M-08
in ``docs/audit/MASTER_AUDIT_REGISTER.md``.

Reading the code is a weak guarantee here for a specific reason: a listening
socket need not be opened by CloneOne to exist in CloneOne's process. Any
dependency, at any depth, can open one on import, and no amount of reading
*this* project's source would show it. That is not hypothetical --
``test_the_only_bind_is_a_third_party_capability_probe`` below documents a
bind that genuinely happens and is genuinely not CloneOne's.

The distinction these tests turn on is **bind versus listen**. Binding a
socket claims a local address; it is what a program does on the way to many
things, including merely asking the operating system a question. Listening is
what makes a process reachable from outside. A server does both. Nothing here
calls ``listen``, and that -- not the absence of all socket activity -- is
what "no port" means.
"""

from __future__ import annotations

import pytest

# The desktop build is an optional extra. Without it these modules used to
# fail at import rather than skip, so anyone working on the Streamlit app saw
# red tests that were not failures -- the most expensive kind, because they
# teach everyone to ignore the colour.
pytest.importorskip("PySide6", reason="install the desktop extra to run the desktop tests")

import socket
from pathlib import Path

import pytest

from tests.network.guard import no_network, recorded_socket_operations

pytestmark = pytest.mark.usefixtures("_isolated_home")


@pytest.fixture
def _isolated_home(tmp_path_factory, monkeypatch):
    """Keep startup away from the owner's real home, as the desktop tests do."""
    home = tmp_path_factory.mktemp("home")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("USERPROFILE", str(home))
    monkeypatch.setenv("APPDATA", str(home / "AppData" / "Roaming"))
    monkeypatch.setenv("QT_QPA_PLATFORM", "offscreen")
    for name in ("OneDrive", "OneDriveConsumer", "OneDriveCommercial"):
        monkeypatch.delenv(name, raising=False)
    return home


def _start_the_application(root: Path):
    """Open a library and build the main window, as launching the app does."""
    from PySide6.QtWidgets import QApplication

    from cloneone.desktop.app import open_library
    from cloneone.desktop.main_window import MainWindow

    application = QApplication.instance() or QApplication(["cloneone-test"])
    lock, state, store = open_library(root)
    try:
        window = MainWindow(store, lock_state=state)
        window.show()
        application.processEvents()
    finally:
        store.index.close()
        lock.release()


class TestTheRecorderWouldNoticeAPort:
    """The assertions below are only worth making if a port would be seen.

    Every test in ``TestStartupOpensNoPort`` asserts an absence. An absence is
    what a broken recorder reports too, so the recorder is shown working first.
    """

    def test_a_listening_socket_is_recorded(self):
        with recorded_socket_operations() as record:
            server = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            try:
                server.bind(("127.0.0.1", 0))
                server.listen(1)
            finally:
                server.close()

        assert record.listened is True
        assert record.of("bind")
        assert record.of("listen")

    def test_an_outbound_attempt_is_recorded(self):
        with recorded_socket_operations() as record:
            client = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
            client.settimeout(0.01)
            try:
                client.connect_ex(("127.0.0.1", 1))
            finally:
                client.close()

        assert record.reached_out is True

    def test_watching_is_stopped_afterwards(self):
        before = socket.socket.bind
        with recorded_socket_operations():
            assert socket.socket.bind is not before
        assert socket.socket.bind is before


class TestStartupOpensNoPort:
    def test_starting_the_application_never_listens(self, tmp_path):
        with recorded_socket_operations() as record:
            _start_the_application(tmp_path / "Lib")

        assert record.of("listen") == []
        assert record.of("accept") == []
        assert not record.listened, (
            "Desktop startup made this process reachable from outside. "
            f"Socket operations observed: {record.calls}"
        )

    def test_starting_the_application_reaches_out_to_nothing(self, tmp_path):
        with recorded_socket_operations() as record:
            _start_the_application(tmp_path / "Lib")

        assert record.of("connect") == []
        assert record.of("connect_ex") == []
        assert not record.reached_out, (
            f"Desktop startup contacted something. Observed: {record.calls}"
        )

    def test_the_application_starts_with_the_network_removed(self, tmp_path):
        # The stronger form of the same claim: not merely that startup did not
        # use the network, but that it cannot have been relying on it.
        with no_network():
            _start_the_application(tmp_path / "Lib")

    def test_the_only_bind_is_a_third_party_capability_probe(self, tmp_path):
        """A bind does happen, it is not CloneOne's, and it never listens.

        ``urllib3`` decides at import time whether the machine has IPv6 by
        binding an ephemeral socket to ``::1`` and closing it again
        (``urllib3/util/connection.py``, ``HAS_IPV6 = _has_ipv6("::1")``). It
        asks the operating system a question; it does not open a port and it
        contacts nothing.

        It reaches a desktop launch because ``cloneone/services/__init__.py``
        imports ``expression``, which imports ``expression_hosts``, which
        imports ``requests`` -- so any import from ``cloneone.services`` pulls
        in the HTTP stack whether or not a request is ever made. That is worth
        knowing and is recorded under M-08, but it is an import-cost
        observation, not a port.

        This test is deliberately written to be *specific* rather than to
        permit binds in general. If a future dependency starts binding
        something else, or binding to a routable address, or following a bind
        with a listen, it fails and someone looks.
        """
        with recorded_socket_operations() as record:
            _start_the_application(tmp_path / "Lib")

        for _name, family, arguments in record.of("bind"):
            address = arguments[0] if arguments else ()
            host, port = address[0], address[1]
            assert family in {str(socket.AF_INET6), str(socket.AF_INET)}
            assert host in {"::1", "127.0.0.1"}, f"bound to {host}, which is not loopback"
            assert port == 0, f"bound to port {port}, which is not an ephemeral request"
        assert not record.listened


class TestTheLibraryLockIsNotAServer:
    """The one place in the desktop code that imports ``socket``."""

    def test_the_lock_opens_no_socket_at_all(self, tmp_path):
        from cloneone.desktop.lock import LibraryLock

        with recorded_socket_operations() as record:
            lock = LibraryLock(tmp_path)
            state = lock.acquire()
            lock.heartbeat()
            lock.release()

        assert state.read_only is False
        assert record.calls == [], (
            "The library lock is a file in the library folder, not a service. "
            f"Observed: {record.calls}"
        )

    def test_the_lock_works_with_the_network_removed(self, tmp_path):
        # socket.gethostname() is a local question and must keep working --
        # the lock writes the machine's name into the lock file so a second
        # person opening the same library on a shared drive is told who holds
        # it. no_network() leaves it alone by design.
        from cloneone.desktop.lock import LibraryLock

        with no_network():
            lock = LibraryLock(tmp_path)
            state = lock.acquire()
            try:
                assert state.read_only is False
                assert lock.host == socket.gethostname()
            finally:
                lock.release()

    def test_a_second_holder_is_refused_without_any_socket(self, tmp_path):
        from cloneone.desktop.lock import LibraryLock

        first = LibraryLock(tmp_path, user="ada", host="one")
        first.acquire()
        try:
            with recorded_socket_operations() as record:
                second = LibraryLock(tmp_path, user="bob", host="two")
                state = second.acquire()
            assert state.read_only is True
            assert "ada" in state.holder
            assert record.calls == []
        finally:
            first.release()
