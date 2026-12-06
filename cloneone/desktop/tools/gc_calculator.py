"""Sequence GC Calculator: what a sequence is made of, along its length.

The arithmetic is ``cloneone.services.sequence_composition``; this screen
only asks for a region and a window and shows what comes back.
"""

from __future__ import annotations

from PySide6.QtWidgets import QLabel, QSpinBox

from cloneone.core.contracts import MoleculeType
from cloneone.desktop.tools.screen import ToolOutput, ToolScreen
from cloneone.desktop.tools.widgets import LineChart, MetricRow, ResultTable
from cloneone.services import sequence_composition as science_sequence_composition
from cloneone.services.export_branding import safe_export_stem
from cloneone.services.sequence_composition import (
    DEFAULT_WINDOW,
    composition,
    composition_csv,
    composition_rows,
    cumulative_gc_skew,
    gc_skew_window,
    gc_window,
    melting_rows,
    skew_turning_points,
)

METHOD = (
    "<b>What is counted, and how</b><br>"
    "&bull; GC share is counted over the whole length, ambiguous bases included in the "
    "denominator, as everywhere else in CloneOne. How many bases are ambiguous is reported "
    "beside it.<br>"
    "&bull; GC skew is (G − C) / (G + C) over a window; a window with no G and no C has no "
    "skew and is left blank rather than called zero.<br>"
    "&bull; The cumulative skew turns near the replication origin and the terminus of a "
    "bacterial chromosome (Lobry 1996; Grigoriev 1998). CloneOne reports where the curve "
    "turns. It does not call an origin: that needs more than a skew.<br>"
    "&bull; Every melting temperature is reported under the rule that produced it. Wallace's "
    "rule and the salt-adjusted GC rule are approximations; the nearest-neighbour value, "
    "where Primer3 is installed, is the one to trust."
)


class GcCalculatorScreen(ToolScreen):
    route = "gc-calculator"
    title = "Sequence GC Calculator"
    description = (
        "Base counts, GC share, GC skew along the sequence, and the melting temperature of a "
        "short region, for the whole record or a chosen part of it."
    )
    run_label = "Calculate composition"
    method_text = METHOD
    method_sources = (science_sequence_composition,)

    # -- settings ----------------------------------------------------------

    def build_settings(self) -> None:
        region = self.add_settings_group("2  Region")
        region.set_help(
            "The whole record unless you narrow it. Shown coordinates are 1-based inclusive; "
            "internally they are 0-based half-open."
        )
        self.start = QSpinBox()
        self.start.setRange(1, 1)
        self.end = QSpinBox()
        self.end.setRange(1, 1)
        self.start.valueChanged.connect(self._follow_region)
        self.end.valueChanged.connect(self._follow_region)
        region.add_pair(("From (1-based)", self.start), ("to (inclusive)", self.end))

        window = self.add_settings_group("3  Window")
        window.set_help(
            "The width of the sliding window the GC share and the skew are measured over, and "
            "how far it moves between measurements. A wide window is smooth and late; a narrow "
            "one is noisy and early."
        )
        self.width = QSpinBox()
        self.width.setRange(5, 100_000)
        self.width.setValue(DEFAULT_WINDOW)
        self.step = QSpinBox()
        self.step.setRange(1, 100_000)
        self.step.setValue(DEFAULT_WINDOW // 2)
        window.add_pair(("Window (bases)", self.width), ("step", self.step))
        self.sodium = QSpinBox()
        self.sodium.setRange(1, 1000)
        self.sodium.setValue(50)
        window.add_stacked("Sodium for the melting rules (mM)", self.sodium)

    # -- the item ----------------------------------------------------------

    def on_item_loaded(self, document) -> None:
        if document.molecule_type is MoleculeType.PROTEIN:
            self.notice.fail("GC is a property of DNA or RNA. Choose a nucleotide record.")
            self.run_bar.set_ready(False, "")
            return
        length = max(1, len(document.sequence))
        for spin in (self.start, self.end):
            spin.blockSignals(True)
            spin.setRange(1, length)
            spin.blockSignals(False)
        self.start.setValue(1)
        self.end.setValue(length)
        self.width.setMaximum(length)
        if self.width.value() > length:
            self.width.setValue(length)
        super().on_item_loaded(document)

    def _follow_region(self) -> None:
        if self.start.value() > self.end.value():
            self.notice.warn("The region starts after it ends.")
            self.run_bar.set_ready(False, "")
            return
        self.notice.clear()
        self.run_bar.set_ready(self.document is not None, "")

    def read_settings(self) -> dict:
        return {
            "start": self.start.value(),
            "end": self.end.value(),
            "width": self.width.value(),
            "step": self.step.value(),
            "sodium": float(self.sodium.value()),
        }

    def running_text(self) -> str:
        return "Counting…"

    # -- running -----------------------------------------------------------

    def run(self, document, settings):
        start, end = int(settings["start"]), int(settings["end"])
        if start > end:
            raise ValueError("The region starts after it ends.")
        region = document.sequence[start - 1 : end]
        width = min(int(settings["width"]), len(region)) or 1
        step = max(1, int(settings["step"]))
        found = composition(region)
        low, high = skew_turning_points(region, width, step)
        return {
            "region": region,
            "start": start,
            "end": end,
            "width": width,
            "step": step,
            "composition": found,
            "rows": composition_rows(region),
            "melting": melting_rows(region, sodium_mm=settings["sodium"]),
            "gc": [
                (position + start - 1, value) for position, value in gc_window(region, width, step)
            ],
            "skew": [
                (position + start - 1, value)
                for position, value in gc_skew_window(region, width, step)
                if value is not None
            ],
            "cumulative": [
                (position + start - 1, value)
                for position, value in cumulative_gc_skew(region, width, step)
            ],
            "turns": (
                None if low is None else low + start - 1,
                None if high is None else high + start - 1,
            ),
            "name": document.name,
        }

    def show_results(self, result) -> None:
        found = result["composition"]
        metrics = MetricRow()
        skew = found.gc_skew
        metrics.show_metrics(
            [
                ("Region", f"{result['start']:,}–{result['end']:,}"),
                ("Length", f"{found.length:,} bp"),
                ("GC", f"{found.gc_percent:.2f}%"),
                ("AT", f"{found.at_percent:.2f}%"),
                ("GC skew", "no G or C" if skew is None else f"{skew:+.4f}"),
                ("Ambiguous bases", f"{found.ambiguous:,}"),
            ]
        )
        self.add_result_widget(metrics)

        table = ResultTable()
        table.fit_to_rows(6)
        table.show_rows(result["rows"])
        self.add_result_section("Base composition", table, shown=True)

        melting = ResultTable()
        melting.fit_to_rows(4)
        melting.show_rows(result["melting"])
        self.add_result_section("Melting temperature", melting, shown=True)

        gc_chart = LineChart(height=170)
        gc_chart.show_series(
            result["gc"], x_label=f"position (window {result['width']} bases)", y_label="GC %"
        )
        self.add_result_section("GC along the sequence", gc_chart, shown=True)

        if result["skew"]:
            skew_chart = LineChart(height=170)
            skew_chart.show_series(
                result["cumulative"], x_label="position", y_label="cumulative GC skew"
            )
            low, high = result["turns"]
            self.add_result_section("Cumulative GC skew", skew_chart, shown=True)
            if low is not None and high is not None:
                note = QLabel(
                    f"The curve is lowest at {low:,} and highest at {high:,}. In a bacterial "
                    "chromosome those turns fall near the replication origin and terminus; "
                    "in a plasmid or a gene they are only where the strand composition "
                    "changes."
                )
                note.setObjectName("muted")
                note.setWordWrap(True)
                self.add_result_widget(note)

        stem = safe_export_stem(result["name"], fallback="composition")
        self.add_save_button(
            "Save the window table as CSV to library",
            lambda: ToolOutput(
                data=composition_csv(
                    result["region"], width=result["width"], step=result["step"]
                ).encode("utf-8"),
                file_name=f"{stem}_gc_windows.csv",
                mime="text/csv",
            ),
        )
