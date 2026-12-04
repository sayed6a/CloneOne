"""Drive every tool in CloneOne for Mac over the test library and record what happens.

This opens a real MainWindow on the test library and, for each case, goes through
the app's own path: the toolbar's ``toolRequested`` signal, the tool pane, the
tool's own screen, its real settings widgets, its real Run button, and its real
Save buttons. Nothing calls a service function directly.
"""

from __future__ import annotations

import json
import os
import sys
import traceback
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
HOME = Path(os.environ["RUN_HOME"])
os.environ["HOME"] = str(HOME)

from PySide6.QtCore import QEventLoop, QTimer
from PySide6.QtWidgets import QApplication

from cloneone.desktop.library_store import LibraryStore
from cloneone.desktop.lock import LockState
from cloneone.desktop.main_window import MainWindow
from cloneone.desktop.tool_catalog import all_entries, entry_for_route

sys.path.insert(0, str(Path(__file__).resolve().parent))
LIB = Path(sys.argv[1])
OUT = Path(sys.argv[2])
ONLY = set(sys.argv[3].split(",")) if len(sys.argv) > 3 and sys.argv[3] else None

RESULTS: list[dict] = []


# --------------------------------------------------------------- utilities --
def pump(ms: int = 60) -> None:
    loop = QEventLoop()
    QTimer.singleShot(ms, loop.quit)
    loop.exec()


def wait_for(signal, timeout_ms: int = 60000) -> bool:
    loop = QEventLoop()
    fired = {"ok": False}

    def done(*_args):
        fired["ok"] = True
        loop.quit()

    signal.connect(done)
    timer = QTimer()
    timer.setSingleShot(True)
    timer.timeout.connect(loop.quit)
    timer.start(timeout_ms)
    loop.exec()
    try:
        signal.disconnect(done)
    except (RuntimeError, TypeError):
        pass
    return fired["ok"]


def tables(widget) -> dict:
    """Every result table, metric row and sequence box on the screen, with its content."""
    from cloneone.desktop.tools.widgets import MetricRow, ResultTable, SequenceBox

    names = {}
    for attribute in dir(widget):
        if attribute.startswith("__"):
            continue
        try:
            value = getattr(widget, attribute)
        except Exception:  # noqa: BLE001, S112 - a property that raises is not a result widget
            continue
        if isinstance(value, (ResultTable, MetricRow, SequenceBox)):
            names[id(value)] = attribute

    found = {"tables": {}, "metrics": {}, "sequences": {}}
    for table in widget.findChildren(ResultTable):
        key = names.get(id(table), f"table_{len(found['tables'])}")
        try:
            count = table.row_count()
            columns = table.column_names()
            first = table.model.row_at(0) if count else {}
        except Exception as exc:  # noqa: BLE001
            found["tables"][key] = {"error": f"{type(exc).__name__}: {exc}"}
            continue
        found["tables"][key] = {
            "rows": count,
            "columns": list(columns),
            "first": {k: str(v)[:90] for k, v in list(first.items())[:14]},
        }
    for metric in widget.findChildren(MetricRow):
        pairs = metric.pairs()
        if pairs:
            key = names.get(id(metric), f"metrics_{len(found['metrics'])}")
            found["metrics"][key] = {str(k): str(v)[:60] for k, v in pairs}
    for box in widget.findChildren(SequenceBox):
        text = getattr(box, "_sequence", "") or ""
        if text:
            key = names.get(id(box), f"sequence_{len(found['sequences'])}")
            found["sequences"][key] = {"length": len(text), "head": text[:70], "tail": text[-40:]}
    return found


def result_summary(result) -> dict:
    """The scalar part of whatever the tool returned, for reading the science."""
    out = {}
    extra = {}
    # A tool may return an envelope, a dict, or a dataclass holding an envelope.
    inner = getattr(result, "envelope", None)
    if inner is not None:
        extra["_wrapper"] = type(result).__name__
        issues = getattr(result, "issues", None)
        if issues:
            extra["_issues"] = [
                f"{getattr(getattr(i, 'severity', ''), 'value', getattr(i, 'severity', ''))}: "
                f"{getattr(i, 'message', str(i))}"[:300]
                for i in list(issues)[:20]
            ]
        document = getattr(result, "document", None)
        if document is not None:
            extra["_document"] = {
                "name": str(getattr(document, "name", ""))[:80],
                "length": len(getattr(document, "sequence", "") or ""),
                "topology": str(getattr(document, "topology", "")),
                "features": len(getattr(document, "features", []) or []),
            }
        features = getattr(result, "features", None)
        if features is not None:
            extra["_feature_count"] = len(features)
        result = inner
    payload = getattr(result, "results", None)
    if payload is None and isinstance(result, dict):
        payload = result
    if not isinstance(payload, dict):
        return {"type": type(result).__name__, **extra}
    out.update(extra)
    for key, value in payload.items():
        if isinstance(value, (str, int, float, bool)) or value is None:
            out[key] = str(value)[:200]
        elif isinstance(value, dict):
            inner = {
                k: str(v)[:120]
                for k, v in value.items()
                if isinstance(v, (str, int, float, bool)) or v is None
            }
            out[key] = {"_keys": list(value)[:20], **inner} if inner else {"_keys": list(value)[:20]}
        elif isinstance(value, (list, tuple)):
            out[key] = f"[{len(value)} items]"
        else:
            out[key] = type(value).__name__
    warnings = getattr(result, "warnings", None)
    if warnings:
        out["_warnings"] = [str(w)[:200] for w in list(warnings)[:8]]
    return out


def result_text(widget) -> list[str]:
    """The paragraphs the tool wrote into its results area."""
    from PySide6.QtWidgets import QLabel

    area = getattr(widget, "_results_layout", None)
    if area is None:
        return []
    out = []
    for index in range(area.count()):
        item = area.itemAt(index)
        holder = item.widget() if item is not None else None
        if holder is None:
            continue
        for label in [holder, *holder.findChildren(QLabel)]:
            if isinstance(label, QLabel):
                text = label.text().strip()
                if text and len(text) > 2:
                    out.append(text[:400])
    seen, unique = set(), []
    for text in out:
        if text not in seen:
            seen.add(text)
            unique.append(text)
    return unique[:30]


def describe(widget) -> dict:
    """What the screen is showing now, read off the real widgets."""
    out = {
        "notice_level": widget.notice.level(),
        "notice": widget.notice.text()[:600],
        "run_enabled": widget.run_bar.button.isEnabled(),
        "run_status": widget.run_bar.status_label.text()[:300],
        "sections": list(getattr(widget, "_sections", {})),
        "save_buttons": [
            button.text() for button in widget.save_buttons() if not button.isHidden()
        ],
        "hidden_save_buttons": [
            button.text() for button in widget.save_buttons() if button.isHidden()
        ],
        "has_result": widget.result is not None,
        "widgets": tables(widget),
        "result_text": result_text(widget),
    }
    if widget.result is not None:
        out["result"] = result_summary(widget.result)
    return out


def exports(widget, store) -> list[dict]:
    """Click every Save button and record the file the tool produced."""
    produced: list[dict] = []
    captured: list[tuple] = []
    widget.resultProduced.connect(lambda output, ids: captured.append((output, ids)))
    for button in list(widget.save_buttons()):
        if button.isHidden():
            # A hidden button is not on the screen; a person cannot click it.
            continue
        label = button.text()
        before = len(captured)
        try:
            button.click()
            pump(40)
        except Exception as exc:  # noqa: BLE001
            produced.append({"button": label, "ok": False, "error": f"{type(exc).__name__}: {exc}"})
            continue
        if len(captured) == before:
            produced.append({"button": label, "ok": False,
                             "error": widget.notice.text()[:300] or "no file was produced"})
            continue
        output, _ids = captured[-1]
        produced.append({"button": label, "ok": True, "file": output.file_name,
                         "mime": output.mime, "bytes": len(output.data)})
    return produced


# ------------------------------------------------------------------ driver --
class Runner:
    def __init__(self, store, window):
        self.store = store
        self.window = window
        self.by_path = {}
        for record in store.index.all_items() if hasattr(store.index, "all_items") else []:
            self.by_path[record.rel_path] = record

    def item(self, suffix: str) -> str:
        """The item id of the library file whose path ends with ``suffix``."""
        matches = [record for record in self.all_records() if record.rel_path.endswith(suffix)]
        if not matches:
            raise KeyError(f"no library item ends with {suffix!r}")
        return matches[0].item_id

    def all_records(self):
        return [r for r in self.store.index.all_items() if r.status not in {"trashed","missing"}]

    def open(self, route: str):
        entry = entry_for_route(route)
        self.window.toolRequested.emit(entry)
        pump(80)
        pane = self.window._tool_panes.get(route)
        if pane is None:
            raise RuntimeError("the window opened no pane for this tool")
        screen = pane.native_screen()
        if screen is None:
            raise RuntimeError(f"no native screen: {pane.error_label.text()[:200]}")
        return screen

    def case(self, name, route, *, item=None, setup=None, post=None, run=True, timeout=90000,
             expect="result", fresh=True):
        record = {"case": name, "route": route, "input": item or "(none)", "expect": expect}
        try:
            if fresh and route in self.window._tool_panes:
                # A tool keeps its settings while it stays open, which is what the
                # app is meant to do; each case here starts from a clean screen.
                self.window.close_tool(route)
                pump(60)
            screen = self.open(route)
            if item is not None:
                screen.set_item(self.item(item))
                pump(80)
            if setup is not None:
                setup(screen)
                pump(60)
            record["before_run"] = describe(screen)
            if run and screen.needs_run and screen.needs_item or (run and not screen.needs_item):
                if not screen.run_bar.button.isEnabled():
                    record["status"] = "blocked"
                    record["after_run"] = record["before_run"]
                    RESULTS.append(record)
                    return screen
                screen.run_bar.button.click()
                if not wait_for(screen.runFinished, timeout):
                    record["status"] = "timeout"
                    record["after_run"] = describe(screen)
                    RESULTS.append(record)
                    return screen
            pump(80)
            if post is not None:
                post(screen)
                pump(80)
            after = describe(screen)
            record["after_run"] = after
            if after["has_result"]:
                record["exports"] = exports(screen, self.store)
            record["status"] = (
                "ok" if (after["has_result"] or not screen.needs_run or not screen.needs_item)
                else "no-result"
            )
            if after["notice_level"] == "error":
                record["status"] = "error-notice"
            RESULTS.append(record)
            return screen
        except Exception as exc:  # noqa: BLE001
            record["status"] = "exception"
            record["error"] = f"{type(exc).__name__}: {exc}"
            record["traceback"] = traceback.format_exc()[-2500:]
            RESULTS.append(record)
            return None


# -------------------------------------------------------------- test plan ---
def plan(r: Runner):
    def on(label):
        return ONLY is None or label in ONLY

    # ---- Sequence group ---------------------------------------------------
    if on("orf-finder"):
        r.case("ORF Finder / prokaryotic CDS", "orf-finder", item="KanR_CDS.gb")
        r.case("ORF Finder / EGFP CDS FASTA", "orf-finder", item="EGFP_CDS.fasta")
        r.case("ORF Finder / no start codon", "orf-finder", item="no_start_codon.gb",
               expect="no candidates")
        r.case("ORF Finder / circular across origin", "orf-finder",
               item="circular_junction_orf.gb")
        r.case("ORF Finder / lncRNA (RNA warning)", "orf-finder", item="lncRNA_fragment.gb",
               expect="refused: RNA")
        r.case("ORF Finder / genetic code 1 + min 50 aa", "orf-finder", item="INS_genomic_raw.gb",
               setup=lambda s: (s.minimum_length.setValue(50),
                                s.code_box.setCurrentIndex(s.code_box.findData(1))))
        r.case("ORF Finder / very short ORF", "orf-finder", item="very_short.gb",
               setup=lambda s: s.minimum_length.setValue(1))

    if on("dna-translation"):
        r.case("Translate / EGFP CDS", "dna-translation", item="EGFP_CDS.fasta")
        r.case("Translate / mRNA transcript", "dna-translation", item="IL2_mRNA.gb")
        r.case("Translate / IUPAC ambiguity", "dna-translation", item="ambiguous_iupac.gb")
        r.case("Translate / internal stops", "dna-translation", item="internal_stops.gb")
        r.case("Translate / mixed case", "dna-translation", item="lowercase_mixed.gb")
        r.case("Translate / protein input refused", "dna-translation", item="EGFP_protein.faa",
               expect="refused: protein")

    if on("reverse-complement"):
        def all_ops(s):
            for check in s.operation_checks.values():
                check.setChecked(True)

        def one_op(s):
            list(s.operation_checks.values())[-1].setChecked(True)

        r.case("Complement and Reverse / plasmid, all three operations", "reverse-complement",
               item="pUC19.gb", setup=all_ops)
        r.case("Complement and Reverse / insert, reverse complement only", "reverse-complement",
               item="EGFP_CDS.fasta", setup=one_op)
        r.case("Complement and Reverse / IUPAC ambiguity", "reverse-complement",
               item="ambiguous_iupac.gb", setup=all_ops)
        r.case("Complement and Reverse / no operation selected", "reverse-complement",
               item="pUC19.gb", expect="blocked until an operation is ticked")
        r.case("Complement and Reverse / RNA record", "reverse-complement", item="IL2_mRNA.gb",
               setup=all_ops, expect="refused: RNA")

    if on("gc-calculator"):
        r.case("GC Calculator / plasmid", "gc-calculator", item="pUC19.gb")
        r.case("GC Calculator / AT-rich plant gene", "gc-calculator", item="At_SOD1_genomic.gb")
        r.case("GC Calculator / RNA", "gc-calculator", item="lncRNA_fragment.gb")
        r.case("GC Calculator / protein refused", "gc-calculator", item="EGFP_protein.faa",
               expect="refused: protein")

    if on("sequence-alignment"):
        def two_dna(s):
            from cloneone.desktop.item_reader import read_item
            for name, suffix in (("Mm_SOD1", "Mm_Sod1_CDS.gb"), ("Sc_SOD1", "Sc_SOD1_CDS.gb")):
                rec = r.store.index.get(r.item(suffix))
                doc = read_item(r.store.root / rec.rel_path).documents[0]
                s.others.append((name, doc))
                s.other_list.addItem(name)
            s._update_ready()

        def two_protein(s):
            from cloneone.desktop.item_reader import read_item
            rec = r.store.index.get(r.item("protein_set.faa"))
            for doc in read_item(r.store.root / rec.rel_path).documents[:2]:
                s.others.append((doc.name, doc))
                s.other_list.addItem(doc.name)
            s._update_ready()

        r.case("Alignment / three orthologous CDSs", "sequence-alignment",
               item="Ec_SOD1_CDS.gb", setup=two_dna)
        r.case("Alignment / proteins (BLOSUM62)", "sequence-alignment",
               item="EGFP_protein.faa", setup=two_protein)
        r.case("Alignment / no partner chosen", "sequence-alignment", item="Ec_SOD1_CDS.gb",
               expect="blocked until a partner is added")

    # ---- Plasmids and primers --------------------------------------------
    if on("plasmid-map"):
        r.case("Illustrate / pET28a-EGFP circular", "plasmid-map", item="pET28a_EGFP.gb")
        r.case("Illustrate / pcDNA3.1 circular", "plasmid-map", item="pcDNA3_1.gb")
        r.case("Illustrate / linear annotated genomic", "plasmid-map", item="INS_genomic.gb")
        r.case("Illustrate / unannotated record", "plasmid-map", item="INS_genomic_raw.gb")
        r.case("Illustrate / protein refused", "plasmid-map", item="EGFP_protein.faa",
               expect="refused: protein")

    if on("restriction-sites"):
        r.case("Restriction / pUC19 circular", "restriction-sites", item="pUC19.gb")
        r.case("Restriction / pET28a-EGFP", "restriction-sites", item="pET28a_EGFP.gb")
        r.case("Restriction / linear insert", "restriction-sites", item="EGFP_CDS.fasta")
        r.case("Restriction / IUPAC ambiguity", "restriction-sites", item="ambiguous_iupac.gb")

        def digest(screen):
            """The digest is a second, explicit action after the map is built."""
            if getattr(screen, "digest_button", None) is not None and screen.digest_button.isEnabled():
                screen.digest_button.click()
                pump(400)

        r.case("Restriction / pUC19, then the in-silico digest", "restriction-sites",
               item="pUC19.gb", post=digest)
        r.case("Restriction / pET28a-EGFP, then the in-silico digest", "restriction-sites",
               item="pET28a_EGFP.gb", post=digest)

    if on("primer-design"):
        r.case("Primers / EGFP insert, detection", "primer-design", item="EGFP_CDS.fasta")
        r.case("Primers / plasmid region", "primer-design", item="pET28a_EGFP.gb")
        r.case("Primers / short target", "primer-design", item="very_short.gb",
               expect="refused: too short")

    if on("plasmid-design"):
        def fill(editor, name, sequence, source="user-supplied test library"):
            editor.name_field.setText(name)
            editor.source_field.setText(source)
            editor.sequence_box.setPlainText(sequence)

        def prokaryotic_design(s):
            import parts as PP
            s.expression_box.setCurrentIndex(s.expression_box.findData("Bacterium"))
            fill(s.editors["assembly_linker"], "NdeI-BamHI junction", "CATATGGGATCC")
            fill(s.editors["translation_initiation"], "pET RBS", PP.PET_RBS)
            fill(s.editors["goi_terminator"], "T7 terminator", PP.T7_TERMINATOR)
            fill(s.editors["goi"], "EGFP", PP.EGFP_CDS)
            if "goi_promoter" in s.editors:
                fill(s.editors["goi_promoter"], "T7 promoter", PP.T7_PROMOTER)
            s._refresh()

        def mammalian_design(s):
            import parts as PP
            s.expression_box.setCurrentIndex(s.expression_box.findData("Mammalian cell line"))
            s.assembly_box.setCurrentIndex(s.assembly_box.findData("Gibson Assembly"))
            s.add_selection_check.setChecked(True)
            fill(s.editors["selection_promoter"], "SV40 early promoter",
                 "ATTTGTTTATTGCAGCTTATAATGGTTACAAATAAAGCAATAGCATCACAAATTTCACAAAT")
            fill(s.editors["selection_marker"], "NeoR", PP.KANR_CDS)
            fill(s.editors["selection_terminator"], "SV40 poly(A)", PP.SV40_POLYA)
            fill(s.editors["assembly_linker"], "Gibson junction", "GCTAGCGGCGGCAGCGGT")
            fill(s.editors["translation_initiation"], "Kozak", PP.KOZAK)
            fill(s.editors["goi_terminator"], "BGH poly(A)", PP.BGH_POLYA)
            fill(s.editors["goi"], "human IL2", "ATG" + PP.back_translate(
                __import__("proteins").IL2, "Human", seed=903)[3:])
            if "goi_promoter" in s.editors:
                fill(s.editors["goi_promoter"], "CMV promoter", PP.CMV_PROMOTER)
            s._refresh()

        r.case("Design Plasmid / T7 cassette on the pET28a backbone", "plasmid-design",
               item="pET28a_empty.gb", setup=prokaryotic_design)
        r.case("Design Plasmid / CMV cassette on the pcDNA3.1 backbone", "plasmid-design",
               item="pcDNA3_1.gb", setup=mammalian_design)
        def mcs_cargo_design(s):
            import parts as PP
            s.cargo_box.setCurrentIndex(s.cargo_box.findData("Multiple cloning site"))
            s.vector_box.setCurrentIndex(s.vector_box.findData("Plasmid"))
            s.purpose_box.setCurrentIndex(s.purpose_box.findData("DNA propagation"))
            fill(s.editors["assembly_linker"], "MCS junction", "GCTAGCTAGCTAGC")
            fill(s.editors["translation_initiation"], "RBS", PP.PET_RBS)
            fill(s.editors["goi_terminator"], "rrnB terminator",
                 "CAAATAAAACGAAAGGCTCAGTCGAAAGACTGGGCCTTTCGTTTTATCTGTTGTTTGTCGGTGAACGCTCTC")
            s._refresh()

        def yeast_design(s):
            import parts as PP
            s.expression_box.setCurrentIndex(s.expression_box.findData("Yeast"))
            s.propagation_box.setCurrentIndex(s.propagation_box.findData("Bacterium"))
            s.external_selection_check.setChecked(True)
            fill(s.editors["assembly_linker"], "Golden Gate junction", "GGTCTCAATGGGAGACC")
            fill(s.editors["translation_initiation"], "yeast initiation context", "AAAAAAATGTCT")
            fill(s.editors["goi_terminator"], "CYC1 terminator", PP.CYC1_TERMINATOR)
            fill(s.editors["goi"], "Sc SOD1", "ATG" + PP.back_translate(
                __import__("proteins").SOD1, "S. cerevisiae", seed=904)[3:])
            if "goi_promoter" in s.editors:
                fill(s.editors["goi_promoter"], "GAL1 promoter", PP.GAL1_PROMOTER)
            s.assembly_box.setCurrentIndex(s.assembly_box.findData("Golden Gate"))
            s._refresh()

        def minimal_design(s):
            import parts as PP
            s.expression_box.setCurrentIndex(s.expression_box.findData("Bacterium"))
            # A junction with no common restriction site in it, so the design's
            # MCS-uniqueness check has nothing to legitimately complain about.
            fill(s.editors["assembly_linker"], "Gly-Gly-Ser junction", "GGTGGCGGTTCTGGCGGAGGT")
            fill(s.editors["translation_initiation"], "pET RBS", PP.PET_RBS)
            fill(s.editors["goi_terminator"], "T7 terminator", PP.T7_TERMINATOR)
            fill(s.editors["goi"], "EGFP", PP.EGFP_CDS)
            if "goi_promoter" in s.editors:
                fill(s.editors["goi_promoter"], "T7 promoter", PP.T7_PROMOTER)
            s._refresh()

        r.case("Design Plasmid / minimal ori-only backbone", "plasmid-design",
               item="minimal_backbone.gb", setup=minimal_design)
        r.case("Design Plasmid / MCS cargo on pUC19 (propagation)", "plasmid-design",
               item="pUC19.gb", setup=mcs_cargo_design)
        r.case("Design Plasmid / GAL1 cassette for yeast, Golden Gate", "plasmid-design",
               item="pYES2.gb", setup=yeast_design)
        r.case("Design Plasmid / nothing supplied", "plasmid-design", item="pUC19.gb",
               expect="blocked and says what is missing")

    # ---- GOI optimization and cloning ------------------------------------
    if on("goi-optimization"):
        r.case("GOI Optimization / EGFP for E. coli", "goi-optimization", item="EGFP_CDS.fasta")
        r.case("GOI Optimization / human IL2 CDS", "goi-optimization", item="IL2_CDS.fasta")
        r.case("GOI Optimization / viral RBD", "goi-optimization", item="RBD_codon_optimized.gb")
        r.case("GOI Optimization / protein refused", "goi-optimization", item="EGFP_protein.faa",
               expect="refused: protein")

    if on("rna-optimization"):
        r.case("RNA Optimization / pre-miRNA", "rna-optimization", item="pre_miR21.gb")
        r.case("RNA Optimization / shRNA cassette", "rna-optimization", item="EGFP_shRNA.gb")
        r.case("RNA Optimization / mRNA transcript", "rna-optimization", item="IL2_mRNA.gb")
        r.case("RNA Optimization / minus-strand genomic", "rna-optimization",
               item="pre_miR21_genomic_minus.gb")
        r.case("RNA Optimization / sgRNA", "rna-optimization", item="EMX1_sgRNA.gb")

    if on("cds-expression-cloning"):
        r.case("CDS Expression Cloning / EGFP insert", "cds-expression-cloning",
               item="EGFP_CDS.fasta", run=False, expect="workflow opens on the GOI tab")

    if on("rna-expression-cloning"):
        r.case("RNA Expression Cloning / shRNA", "rna-expression-cloning",
               item="EGFP_shRNA.gb", run=False, expect="workflow opens with the cassette")

    # ---- Construct annotation and verification ---------------------------
    if on("final-construct-annotation"):
        r.case("Final Construct Annotation / pET28a-EGFP", "final-construct-annotation",
               item="pET28a_EGFP.gb")
        r.case("Final Construct Annotation / pcDNA3.1-INS", "final-construct-annotation",
               item="pcDNA3_1_INS.gb")
        r.case("Final Construct Annotation / unannotated", "final-construct-annotation",
               item="INS_genomic_raw.gb")
        r.case("Final Construct Annotation / protein refused", "final-construct-annotation",
               item="EGFP_protein.faa", expect="refused: protein")

    if on("eukaryotic-cassette-validator"):
        r.case("Cassette Validator / pcDNA3.1-INS (HEK293 transient)",
               "eukaryotic-cassette-validator", item="pcDNA3_1_INS.gb")
        r.case("Cassette Validator / pLVX (stable)", "eukaryotic-cassette-validator",
               item="pLVX_EF1a_Puro.gb")
        r.case("Cassette Validator / pFastBac1 (baculovirus)", "eukaryotic-cassette-validator",
               item="pFastBac1.gb")
        r.case("Cassette Validator / pYES2 (S. cerevisiae)", "eukaryotic-cassette-validator",
               item="pYES2.gb")
        r.case("Cassette Validator / pPICZalpha (K. phaffii)", "eukaryotic-cassette-validator",
               item="pPICZalpha.gb")
        r.case("Cassette Validator / pCAMBIA (plant, unsupported host)",
               "eukaryotic-cassette-validator", item="pCAMBIA1300.gb")

    if on("sequenced-construct-validation"):
        def add_reads(s, *suffixes):
            s.read_ids = [r.item(suffix) for suffix in suffixes]
            s._read_sequences()

        def insert_goi(s):
            index = next(
                (n for n in range(s.goi_box.count()) if "EGFP" in s.goi_box.itemText(n)), 0
            )
            s.goi_box.setCurrentIndex(index)

        def tiled(s):
            insert_goi(s)
            add_reads(s, "clone12_tiled_reads.fasta")

        r.case("Sequenced Validation / insert fully tiled, 2x depth",
               "sequenced-construct-validation", item="pET28a_EGFP_clone3.gb", setup=tiled,
               expect="PASS")
        r.case("Sequenced Validation / partial reads against the insert",
               "sequenced-construct-validation", item="pET28a_EGFP_clone3.gb",
               setup=lambda s: (insert_goi(s), add_reads(s, "clone3_sanger_reads.fasta")),
               expect="FAIL on coverage, identity still 100%")
        r.case("Sequenced Validation / matching reads", "sequenced-construct-validation",
               item="pET28a_EGFP_clone3.gb",
               setup=lambda s: add_reads(s, "clone3_sanger_reads.fasta"))
        r.case("Sequenced Validation / read with one substitution",
               "sequenced-construct-validation", item="pET28a_EGFP_clone3.gb",
               setup=lambda s: add_reads(s, "clone7_mismatch_read.fasta"),
               expect="one variant reported")
        r.case("Sequenced Validation / no reads added", "sequenced-construct-validation",
               item="pET28a_EGFP_clone3.gb", expect="blocked until a read is added")

    # ---- Protein and RNA analysis ----------------------------------------
    if on("protein-analysis"):
        r.case("Protein Analysis / EGFP protein FASTA", "protein-analysis",
               item="EGFP_protein.faa")
        r.case("Protein Analysis / annotated GenPept", "protein-analysis",
               item="INS_preproinsulin.gp")
        r.case("Protein Analysis / nucleotide translated", "protein-analysis",
               item="Ec_SOD1_CDS.gb")
        def pick_product(s):
            if s.product_box.count() > 1:
                s.product_box.setCurrentIndex(1)

        r.case("Protein Analysis / RNA transcript, first product", "protein-analysis",
               item="IL2_mRNA.gb", setup=pick_product)
        r.case("Protein Analysis / internal stops, product chooser", "protein-analysis",
               item="internal_stops.gb", setup=pick_product)

    if on("prokaryotic-expression-analysis"):
        r.case("Prokaryotic Expression / E. coli CDS", "prokaryotic-expression-analysis",
               item="Ec_SOD1_CDS.gb")
        r.case("Prokaryotic Expression / protein only", "prokaryotic-expression-analysis",
               item="EGFP_protein.faa")
        r.case("Prokaryotic Expression / viral RBD", "prokaryotic-expression-analysis",
               item="RBD_codon_optimized.gb")

    if on("protein-targeting"):
        r.case("Protein Targeting / motif probe", "protein-targeting", item="targeting_probe.gp")
        r.case("Protein Targeting / preproinsulin", "protein-targeting",
               item="INS_preproinsulin.gp")
        r.case("Protein Targeting / cytosolic SOD1", "protein-targeting", item="protein_set.faa")
        r.case("Protein Targeting / DNA refused", "protein-targeting", item="EGFP_CDS.fasta",
               expect="refused: DNA")

    if on("eukaryotic-sequence-analysis"):
        def as_type(name):
            def apply(s):
                index = s.input_type_box.findData(name)
                assert index >= 0, name
                s.input_type_box.setCurrentIndex(index)
            return apply

        def genomic_plus_transcript(s):
            from cloneone.desktop.item_reader import read_item
            as_type("Genomic DNA + transcript/cDNA")(s)
            rec = r.store.index.get(r.item("INS_cDNA.gb"))
            s.transcript_document = read_item(r.store.root / rec.rel_path).documents[0]
            s.transcript_label.setText(rec.name)
            s._update_ready()

        ANNOTATED = "Annotated genomic DNA"
        r.case("Eukaryotic Analysis / annotated genomic, 3 exons / 2 introns",
               "eukaryotic-sequence-analysis", item="INS_genomic.gb", setup=as_type(ANNOTATED))
        r.case("Eukaryotic Analysis / same locus, raw-splice hypotheses",
               "eukaryotic-sequence-analysis", item="INS_genomic_raw.gb",
               setup=as_type("Unannotated genomic DNA"))
        r.case("Eukaryotic Analysis / plant gene, 2 exons / 1 intron",
               "eukaryotic-sequence-analysis", item="At_SOD1_genomic.gb",
               setup=as_type(ANNOTATED))
        r.case("Eukaryotic Analysis / minus-strand annotated gene",
               "eukaryotic-sequence-analysis", item="At_minus_strand_gene.gb",
               setup=as_type(ANNOTATED))
        r.case("Eukaryotic Analysis / genomic aligned to its own cDNA",
               "eukaryotic-sequence-analysis", item="INS_genomic.gb",
               setup=genomic_plus_transcript)
        r.case("Eukaryotic Analysis / transcript or mRNA", "eukaryotic-sequence-analysis",
               item="IL2_mRNA.gb", setup=as_type("Transcript or mRNA"))
        r.case("Eukaryotic Analysis / GenPept protein", "eukaryotic-sequence-analysis",
               item="INS_preproinsulin.gp")
        r.case("Eukaryotic Analysis / CDS only (default interpretation)",
               "eukaryotic-sequence-analysis", item="Mm_Sod1_CDS.gb")
        r.case("Eukaryotic Analysis / annotated locus read as a CDS (default type)",
               "eukaryotic-sequence-analysis", item="INS_genomic.gb",
               expect="the default type ignores the exon model")

    if on("rna-analysis"):
        for label, suffix in (("pre-miRNA hairpin", "pre_miR21.gb"),
                              ("tRNA", "tRNA_Ala.gb"),
                              ("5S rRNA", "rRNA_5S.gb"),
                              ("lncRNA", "lncRNA_fragment.gb"),
                              ("sgRNA", "EMX1_sgRNA.gb"),
                              ("shRNA cassette", "EGFP_shRNA.gb"),
                              ("mRNA", "IL2_mRNA.gb"),
                              ("siRNA strands", "siRNA_duplexes.fasta"),
                              ("RNA written with T", "rna_with_t.gb")):
            r.case(f"RNA Analysis / {label}", "rna-analysis", item=suffix)
        r.case("RNA Analysis / protein refused", "rna-analysis", item="EGFP_protein.faa",
               expect="refused: protein")

    # ---- Advanced ---------------------------------------------------------
    if on("crispr-guide-finder"):
        r.case("CRISPR / EMX1 target, SpCas9", "crispr-guide-finder", item="EMX1_target.gb")
        r.case("CRISPR / E. coli locus", "crispr-guide-finder", item="Ec_sodA_locus.gb")
        r.case("CRISPR / plasmid, whole molecule", "crispr-guide-finder", item="pET28a_EGFP.gb")
        r.case("CRISPR / AT-rich plant gene", "crispr-guide-finder", item="At_SOD1_genomic.gb")
        r.case("CRISPR / RNA refused", "crispr-guide-finder", item="EMX1_sgRNA.gb",
               expect="refused: RNA")

    if on("lambda-red"):
        def cassette(s):
            from cloneone.desktop.item_reader import read_item
            rec = r.store.index.get(r.item("FRT_CmR_donor.gb"))
            doc = read_item(r.store.root / rec.rel_path).documents[0]
            s.cassette_box.setPlainText(doc.sequence)
            s.cassette_name = rec.name

        def deletion(s):
            index = s.operation_box.findData("Delete the target region")
            if index >= 0:
                s.operation_box.setCurrentIndex(index)

        r.case("Lambda Red / replace sodA with the FRT-CmR cassette", "lambda-red",
               item="Ec_sodA_locus.gb", setup=cassette)
        r.case("Lambda Red / delete the target region", "lambda-red",
               item="Ec_sodA_locus.gb", setup=deletion)
        r.case("Lambda Red / no cassette supplied", "lambda-red", item="Ec_sodA_locus.gb",
               expect="blocked until a cassette is supplied")
        r.case("Lambda Red / protein refused", "lambda-red", item="EGFP_protein.faa",
               expect="refused: protein")

    # ---- Guides -----------------------------------------------------------
    if on("guides"):
        for route, label in (("guide-cloning-strategy", "Cloning Strategy"),
                             ("guide-genome-integration", "Genome Integration"),
                             ("guide-crispr-systems", "CRISPR-Cas Systems")):
            r.case(f"Guide / {label}", route, run=False, expect="reading screen")


def main():
    # Qt needs an application object alive for the whole run.
    QApplication.instance() or QApplication([])
    store = LibraryStore.open(LIB)
    store.scan()
    window = MainWindow(store, lock_state=LockState(False, ""))
    window.show()
    pump(200)

    runner = Runner(store, window)
    items = runner.all_records()
    print(f"library: {len(items)} items indexed", flush=True)

    catalog = {entry.route for entry in all_entries()}
    native = set(__import__("cloneone.desktop.tools.registry", fromlist=["x"]).NATIVE_SCREENS)
    print(f"catalog routes: {len(catalog)}, native screens: {len(native)}", flush=True)
    print(f"catalog routes without a screen: {sorted(catalog - native)}", flush=True)

    plan(runner)

    window._quit_confirmed = True
    window.close()
    pump(100)

    OUT.write_text(json.dumps(RESULTS, indent=2), encoding="utf-8")
    counts: dict[str, int] = {}
    for item in RESULTS:
        counts[item["status"]] = counts.get(item["status"], 0) + 1
    print(f"\n{len(RESULTS)} cases run: " + ", ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
