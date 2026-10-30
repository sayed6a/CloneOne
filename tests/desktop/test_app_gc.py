import gc

from PySide6.QtCore import QObject

from cloneone.desktop.app import collect_garbage_on_main_thread


def test_cycle_collection_runs_only_on_the_main_thread(qtbot):
    parent = QObject()
    try:
        timer = collect_garbage_on_main_thread(parent)
        assert gc.isenabled() is False
        assert timer.isActive() and timer.interval() == 2000
        assert timer.parent() is parent
    finally:
        gc.enable()
        parent.deleteLater()
