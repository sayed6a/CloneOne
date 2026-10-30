"""Run slow work (reading big files) off the window's thread."""

from __future__ import annotations

from collections.abc import Callable

from PySide6.QtCore import QObject, QRunnable, QThreadPool, Signal, Slot


class _Relay(QObject):
    """Lives on the window's thread, so its slots run there."""

    done = Signal(object)
    failed = Signal(str)

    def __init__(self, on_done: Callable, on_error: Callable | None):
        super().__init__()
        self._on_done = on_done
        self._on_error = on_error
        self.done.connect(self._finish_done)
        self.failed.connect(self._finish_failed)

    @Slot(object)
    def _finish_done(self, result) -> None:
        _running.discard(self)
        self._on_done(result)

    @Slot(str)
    def _finish_failed(self, message: str) -> None:
        _running.discard(self)
        if self._on_error is not None:
            self._on_error(message)


_running: set[_Relay] = set()


class _Job(QRunnable):
    def __init__(self, function: Callable, relay: _Relay):
        super().__init__()
        self._function = function
        self._relay = relay

    def run(self) -> None:
        try:
            result = self._function()
        except Exception as exc:  # noqa: BLE001 - reported to the window as a message.
            self._relay.failed.emit(str(exc))
            return
        self._relay.done.emit(result)


def run_in_background(
    function: Callable, on_done: Callable, on_error: Callable | None = None
) -> None:
    relay = _Relay(on_done, on_error)
    _running.add(relay)
    QThreadPool.globalInstance().start(_Job(function, relay))
