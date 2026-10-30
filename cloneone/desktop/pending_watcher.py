"""Notice tool results waiting in ``.cloneone/pending/``."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QObject, QTimer, Signal

from cloneone.desktop_bridge import PendingResult, list_pending


class PendingWatcher(QObject):
    """``resultAdded`` fires for each result that arrives while the window is open;
    results already waiting at start only appear in the sidebar."""

    resultAdded = Signal(object)
    changed = Signal()

    def __init__(self, root: Path, parent: QObject | None = None, interval_ms: int = 1000):
        super().__init__(parent)
        self.root = Path(root)
        self._known: dict[str, PendingResult] = {
            result.result_id: result for result in list_pending(self.root)
        }
        self._timer = QTimer(self)
        self._timer.setInterval(interval_ms)
        self._timer.timeout.connect(self.check_now)
        self._timer.start()

    def results(self) -> list[PendingResult]:
        return list(self._known.values())

    def get(self, result_id: str) -> PendingResult | None:
        return self._known.get(result_id)

    def check_now(self) -> None:
        current = {result.result_id: result for result in list_pending(self.root)}
        added = [result for key, result in current.items() if key not in self._known]
        removed = set(self._known) - set(current)
        self._known = current
        if added or removed:
            self.changed.emit()
        for result in added:
            self.resultAdded.emit(result)

    def stop(self) -> None:
        self._timer.stop()
