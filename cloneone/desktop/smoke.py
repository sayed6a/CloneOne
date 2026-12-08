"""A run-through of the built app, for a machine no one is sitting at.

``CloneOne --smoke-test`` (see packaging/cloneone_launcher.py) uses the real
window on the real display: it makes a library in a temporary folder, adds a
sequence, opens it, opens every tool, runs ORF Finder and saves its table to
the library, runs primer design, opens a tool menu, and takes screenshots on
the way. Each step is recorded as passed or failed with what was seen, and one
failing step does not stop the others. The build runs it on Windows, where no
one can look at the window, so that what does not work is found there.
"""

from __future__ import annotations

import json
import os
import tempfile
import time
import traceback
from dataclasses import asdict, dataclass
from pathlib import Path

KANR = (
    "ATGAGCCATATTCAACGGGAAACGTCTTGCTCGAGGCCGCGATTAAATTCCAACATGGATGCTGATTTATATGGGTATAAATGG"
    "GCTCGCGATAATGTCGGGCAATCAGGTGCGACAATCTATCGATTGTATGGGAAGCCCGATGCGCCAGAGTTGTTTCTGAAACAT"
    "GGCAAAGGTAGCGTTGCCAATGATGTTACAGATGAGATGGTCAGACTAAACTGGCTGACGGAATTTATGCCTCTTCCGACCATC"
    "AAGCATTTTATCCGTACTCCTGATGATGCATGGTTACTCACCACTGCGATCCCCGGTAAAACAGCATTCCAGGTATTAGAAGAA"
    "TATCCTGATTCAGGTGAAAATATTGTTGATGCGCTGGCAGTGTTCCTGCGCCGGTTGCATTCGATTCCTGTTTGTAATTGTCCT"
    "TTTAACAGCGATCGCGTATTTCGTCTCGCTCAGGCGCAATCACGAATGAATAACGGTTTGGTTGATGCGAGTGATTTTGATGAC"
    "GAGCGTAATGGTTGGCCTGTTGAACAAGTCTGGAAAGAAATGCATAAGTTTTTGCCATTCTCACCGGATTCAGTCGTCACTCAT"
    "GGTGATTTCTCACTTGATAACCTTATTTTTGACGAGGGGAAATTAATAGGTTGTATTGATGTTGGACGAGTCGGAATCGCAGAC"
    "CGATACCAGGATCTTGCCATCCTATGGAACTGCCTCGGTGAGTTTTCTCCTTCATTACAGAAACGGCTTTTTCAAAAATATGGT"
    "ATTGATAATCCTGATATGAATAAATTGCAGTTTCATTTGATGCTCGATGAGTTTTTCTAA"
)


@dataclass
class Step:
    name: str
    passed: bool
    detail: str
    seconds: float


class SmokeRun:
    def __init__(self, out_dir: Path):
        self.out_dir = Path(out_dir)
        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.steps: list[Step] = []
        self.screenshots: list[Path] = []

    def step(self, name: str, action) -> object:
        started = time.monotonic()
        try:
            detail = action()
            self.steps.append(Step(name, True, str(detail or "ok"), time.monotonic() - started))
            return detail
        except Exception as exc:  # noqa: BLE001 - every failure is a finding, not a stop
            last = traceback.format_exception(exc)[-3:]
            text = f"{type(exc).__name__}: {exc} | {''.join(last).strip()[-600:]}"
            self.steps.append(Step(name, False, text, time.monotonic() - started))
            return None

    def screenshot(self, widget, name: str) -> str:
        from PySide6.QtWidgets import QApplication

        QApplication.processEvents()
        path = self.out_dir / f"{len(self.screenshots) + 1}-{name}.png"
        pixmap = widget.grab()
        if pixmap.isNull() or not pixmap.save(str(path)):
            raise RuntimeError(f"could not capture {name}")
        self.screenshots.append(path)
        return f"{path.name} {pixmap.width()}x{pixmap.height()}"

    def write_report(self) -> Path:
        report = self.out_dir / "smoke-report.json"
        data = {
            "passed": all(step.passed for step in self.steps),
            "steps": [asdict(step) for step in self.steps],
            "screenshots": [path.name for path in self.screenshots],
        }
        report.write_text(json.dumps(data, indent=2), encoding="utf-8")
        return report


def _wait(predicate, timeout_s: float, what: str) -> None:
    from PySide6.QtWidgets import QApplication

    deadline = time.monotonic() + timeout_s
    while not predicate():
        if time.monotonic() > deadline:
            raise TimeoutError(f"gave up waiting for {what} after {timeout_s:.0f} s")
        QApplication.processEvents()
        time.sleep(0.02)


def _run_screen(screen, timeout_s: float) -> None:
    finished = []
    screen.runFinished.connect(lambda *args: finished.append(True))
    screen.run_bar.button.click()
    _wait(lambda: finished, timeout_s, f"{screen.route} to finish")


def run(out_dir: Path) -> SmokeRun:
    """Go through the app as a person would; return what happened at each step."""

    from PySide6.QtWidgets import QApplication

    from cloneone import desktop_bridge, extras
    from cloneone.desktop import host, theme
    from cloneone.desktop.app import open_library
    from cloneone.desktop.item_list import modified_text
    from cloneone.desktop.main_window import ABOUT_TEXT, MainWindow
    from cloneone.desktop.tool_catalog import TOOL_SECTIONS, all_entries, entry_for_route
    from cloneone.services.primer3_runtime import has_primer3

    smoke = SmokeRun(out_dir)
    app = QApplication.instance() or QApplication(["CloneOne"])
    theme.apply(app)
    extras.enable()
    workspace = Path(tempfile.mkdtemp(prefix="cloneone-smoke-"))
    root = workspace / "CloneOne Library"
    state: dict = {}

    def open_it():
        lock, lock_state, store = open_library(root)
        state.update(lock=lock, lock_state=lock_state, store=store)
        if lock_state.read_only:
            raise RuntimeError(f"opened read-only, held by {lock_state.holder}")
        return f"library at {root}"

    if smoke.step("open a new library", open_it) is None:
        return smoke
    store = state["store"]
    os.environ[desktop_bridge.ENV_ROOT] = str(store.root)

    def add_sequence():
        project = store.create_project("Smoke test")
        folder = store.create_folder(project, "Inserts")
        record = store.new_sequence(folder, "KanR", KANR)
        state["record"] = record
        return f"{record.name}: {record.length} {record.unit}, modified {modified_text(record)}"

    smoke.step("add a sequence", add_sequence)

    def show_window():
        window = MainWindow(store, lock_state=state["lock_state"])
        window.resize(1280, 800)
        window.show()
        state["window"] = window
        _wait(lambda: window.isVisible(), 10, "the window to show")
        return f"{window.width()}x{window.height()}, screen {app.primaryScreen().name()}"

    if smoke.step("show the main window", show_window) is None:
        return smoke
    window = state["window"]

    def open_sequence():
        record = state["record"]
        window.open_item(record.item_id)
        QApplication.processEvents()
        title = window.centre_tabs.tabText(window.centre_tabs.currentIndex())
        if title != record.name:
            raise AssertionError(f"tab is {title!r}, expected {record.name!r}")
        return f"tab {title!r}; {smoke.screenshot(window, 'sequence-open')}"

    smoke.step("open the sequence", open_sequence)

    def every_tool():
        missing = []
        opened = 0
        for entry in all_entries():
            if not entry.ready:
                continue
            window.open_tool(entry)
            QApplication.processEvents()
            if window.tool_pane.native_screen() is None:
                missing.append(entry.route)
            opened += 1
        if missing:
            raise AssertionError(f"no screen for {missing}")
        return f"{opened} tools opened"

    smoke.step("open every tool", every_tool)

    def orf_finder_and_save():
        record = state["record"]
        window.open_tool(entry_for_route("orf-finder"))
        screen = window.tool_pane.native_screen()
        screen.set_item(record.item_id)
        _run_screen(screen, 60)
        before = {item.item_id for item in store.index.all_items()}
        screen.save_button("Save ORF candidates as CSV to library").click()
        _wait(lambda: getattr(window, "active_dialog", None) is not None, 10, "the Save sheet")
        sheet = window.active_dialog
        smoke.screenshot(window, "save-sheet")
        sheet.save_button.click()
        QApplication.processEvents()
        new = [item for item in store.index.all_items() if item.item_id not in before]
        if len(new) != 1:
            raise AssertionError(f"{len(new)} items saved")
        path = store.path_of(new[0].item_id)
        if not path.is_file():
            raise AssertionError(f"{path} is not on disk")
        return f"saved {path.name}; pending left: {len(desktop_bridge.list_pending(store.root))}"

    smoke.step("run ORF Finder and save its table", orf_finder_and_save)

    def primer_design():
        record = state["record"]
        window.open_tool(entry_for_route("primer-design"))
        screen = window.tool_pane.native_screen()
        screen.set_item(record.item_id)
        if not has_primer3():
            # Neither app carries Primer3: the tool must say what to install.
            said = screen.run_bar.status_label.text()
            shot = smoke.screenshot(window, "primer-design")
            if "primer3-py" not in said:
                raise AssertionError(f"the tool does not say to install primer3-py: {said!r}; {shot}")
            return f"Primer3 not installed; the tool asks for primer3-py; {shot}"
        _run_screen(screen, 120)
        rows = screen.primer_table.proxy.rowCount()
        shot = smoke.screenshot(window, "primer-design")
        if rows == 0:
            raise AssertionError(f"no primer pairs; {shot}")
        return f"{rows} primer pairs; {shot}"

    smoke.step("design primers, or ask for Primer3", primer_design)

    def tool_menu():
        section = TOOL_SECTIONS[0]
        group = section.groups[0]
        panel = window.group_menu(group.key)
        panel.show()
        QApplication.processEvents()
        cut = [row.label_text for row in panel.rows_in_order if row.is_elided]
        shot = smoke.screenshot(panel, "tool-menu")
        panel.hide()
        return f"group {group.key!r}, width {panel.width()}, names cut short: {cut}; {shot}"

    smoke.step("open a tool menu", tool_menu)

    def platform_words():
        about_primer3 = "Primer3 is not included" not in ABOUT_TEXT
        return (
            f"{host.THIS_COMPUTER!r}, {host.SHOW_IN_FILE_MANAGER!r}, font {host.MONOSPACE_FONT!r}, "
            f"settings {host.support_dir()}, About says Primer3 included: {about_primer3}, "
            f"this process alive: {host.process_alive(os.getpid())}"
        )

    smoke.step("platform details", platform_words)

    def close_window():
        window._quit_confirmed = True
        window.close()
        state["lock"].release()
        store.index.close()
        return "closed"

    smoke.step("close the window", close_window)
    return smoke


def main(out_dir: str | None = None) -> int:
    target = Path(out_dir or os.environ.get("CLONEONE_SMOKE_DIR") or tempfile.mkdtemp())
    smoke = run(target)
    smoke.write_report()
    return 0 if smoke.steps and all(step.passed for step in smoke.steps) else 1
