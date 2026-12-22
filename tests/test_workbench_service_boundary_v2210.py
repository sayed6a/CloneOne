"""M-06: what `cloneone/ui/workbench.py` reaches past the service layer for.

The register's correction for M-06 is "route new work through services;
migrate opportunistically" -- explicitly *not* a rewrite, because 33 web tests
read that source for its wording and mechanical refactoring would churn them.
It also records, as the reason the finding is still open, that "the parity
tests above only cover the fourteen shared tools, so divergence here is
unguarded".

This file closes that second half without touching the first. It does three
things, and the distinction between them matters:

**It records the surface.** `workbench.py` imports 113 names from
`cloneone.legacy`. Twenty-nine of them are *also* imported by a service, and
only those twenty-nine can diverge: for the other eighty-four there is no
service to disagree with, so they are outside the service layer rather than
bypassing it. That distinction is the thing the register's prose did not make.

**It turns the correction into a gate.** "Route new work through services" is
advice until something checks it. If `workbench.py` gains a direct import of a
legacy name that a service already wraps, `test_the_bypass_surface_is_what_is
_recorded` fails and names it, which is the moment to use the service instead.
It is deliberately a *set* comparison and not a count, so that migrating a name
out of workbench fails too -- with a message saying to shorten the list, which
is the good direction and should still be a deliberate edit.

**It proves the current bypasses are harmless where that is provable.** For
three of the twenty-nine, the same input can be pushed through both paths and
the results compared directly. That is what says the duplication is not already
a divergence. It is evidence about today, not a guarantee: the gate above is
what keeps it true.

What this file does not do is claim M-06 is resolved. The architectural
inconsistency is still there, 3,172 lines of it. What is no longer true is that
it is *unguarded*.
"""

from __future__ import annotations

import ast
from dataclasses import asdict
from pathlib import Path

import pytest

from cloneone.core.contracts import SequenceDocument
from cloneone.legacy.primer_tools import primer_metrics
from cloneone.legacy.restriction_tools import commercial_site_scan
from cloneone.legacy.sequence_utils import gc_percent
from cloneone.services import compatibility as compat

ROOT = Path(__file__).resolve().parents[1]
WORKBENCH = ROOT / "cloneone" / "ui" / "workbench.py"
SERVICES = ROOT / "cloneone" / "services"

#: The legacy names imported by both `workbench.py` and at least one service.
#: Each of these is computed twice in the program -- once directly by the web
#: workbench, once through a typed service for the desktop -- so each is a
#: place the two interfaces could answer differently.
BYPASS_SURFACE = frozenset({
    ("enzyme_data", "ENZYMES"),
    ("enzyme_data", "TYPE_IIS"),
    ("enzyme_data", "conventional_site_addition_names"),
    ("expression_architecture", "design_expression_construct"),
    ("expression_architecture", "donor_expression_transition"),
    ("expression_architecture", "resolve_component"),
    ("expression_tools", "PREFERRED"),
    ("expression_tools", "RESTRICTION_SITES"),
    ("expression_tools", "buffer_guidance"),
    ("expression_tools", "expression_assessment"),
    ("expression_tools", "optimize_cds"),
    ("expression_tools", "optimize_disfavored_cds"),
    ("final_review_tools", "payload_document_from_record"),
    ("primer_tools", "design_sanger_primers"),
    ("primer_tools", "optimize_terminal_annealing_primers"),
    ("primer_tools", "primer_metrics"),
    ("primer_tools", "suggest_ladder"),
    ("primer_tools", "validate_ladder"),
    ("restriction_tools", "commercial_site_scan"),
    ("restriction_tools", "cut_positions"),
    ("restriction_tools", "restriction_sites"),
    ("sanger_tools", "infer_clone_group"),
    ("sequence_utils", "coding_boundary_summary"),
    ("sequence_utils", "gc_percent"),
    ("sequence_utils", "parse_sequence_upload"),
    ("sequence_utils", "reverse_complement"),
    ("visualization", "linear_map_svg"),
    ("visualization", "plasmid_raster"),
    ("visualization", "plasmid_svg"),
})

SEQUENCE = (
    "ATGGAATTCGGTACCAAGCTTGGATCCGAGCTCGTCGACCTGCAGGCATGCAAGCTTGGCACTGGCCGTCGT"
    "TTTACAACGTCGTGACTGGGAAAACCCTGGCGTTACCCAACTTAATCGCCTTGCAGCACATCCCCCTTTCGC"
)


def _legacy_imports(path: Path) -> set[tuple[str, str]]:
    """Every `(module, name)` the file imports from `cloneone.legacy`."""
    found: set[tuple[str, str]] = set()
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom) and (node.module or "").startswith(
            "cloneone.legacy."
        ):
            module = node.module.split("cloneone.legacy.", 1)[1]
            found.update((module, alias.name) for alias in node.names)
    return found


def _service_imports() -> set[tuple[str, str]]:
    found: set[tuple[str, str]] = set()
    for path in SERVICES.glob("*.py"):
        found |= _legacy_imports(path)
    return found


@pytest.fixture
def document() -> SequenceDocument:
    from cloneone.services.sequence_io import parse_pasted_sequences

    return parse_pasted_sequences(f">bypass\n{SEQUENCE}\n")[0]


class TestTheSurface:
    def test_the_bypass_surface_is_what_is_recorded(self):
        """The gate. A new direct import of something a service already wraps
        is the thing M-06 asks not to happen, and this is what notices."""

        measured = _legacy_imports(WORKBENCH) & _service_imports()
        added = sorted(measured - BYPASS_SURFACE)
        removed = sorted(BYPASS_SURFACE - measured)
        assert not added, (
            f"workbench.py now reaches past the service layer for {added}, which "
            "a service already wraps. M-06 asks that new work go through the "
            "service instead; if this import is deliberate, add it to "
            "BYPASS_SURFACE with a note saying why."
        )
        assert not removed, (
            f"{removed} no longer bypasses the service layer, which is the good "
            "direction -- remove it from BYPASS_SURFACE and from the count in "
            "this file's docstring."
        )

    def test_most_of_what_the_workbench_imports_has_no_service_to_diverge_from(self):
        """The distinction the register's prose did not draw.

        A name no service imports is *outside* the service layer, not
        bypassing it: there is no second implementation to disagree with. Only
        the overlap is a parity risk, and it is a quarter of the imports.
        """
        workbench = _legacy_imports(WORKBENCH)
        overlap = workbench & _service_imports()
        assert len(overlap) == len(BYPASS_SURFACE)
        assert len(workbench - overlap) > len(overlap), (
            "the shape of this finding has changed: most legacy names the "
            "workbench imports used to have no service counterpart at all"
        )

    def test_the_workbench_still_bypasses_enough_to_keep_m06_open(self):
        """Guards against this file being read as a closure.

        M-06 is open. If the surface ever empties, that is worth noticing
        deliberately rather than leaving a file that silently tests nothing.
        """
        assert _legacy_imports(WORKBENCH) & _service_imports(), (
            "nothing bypasses the service layer any more; M-06 may be closable "
            "and this file's premise is spent"
        )


class TestTheBypassesThatCanBeCompared:
    """Three of the twenty-nine, pushed through both paths on one input."""

    def test_the_primer_metrics_service_adds_no_science(self):
        """`primer_metrics_result` wraps the same call the workbench makes, so
        the numbers must be identical -- the envelope adds provenance, not
        arithmetic."""
        annealing = SEQUENCE[:22]
        direct = asdict(primer_metrics(annealing, annealing, ""))
        through = compat.primer_metrics_result(annealing, annealing, "").results["metrics"]
        assert through == direct

    def test_the_restriction_scan_service_adds_no_science(self, document):
        """Same sites, and the service derives `circular` from the document's
        topology where the workbench passes it positionally."""
        assert document.topology == "linear"
        envelope = compat.restriction_scan_result(document)
        assert envelope.settings["circular"] is False
        assert envelope.results["sites"] == commercial_site_scan(document.sequence, False)
        assert compat.restriction_scan_result(document, circular=True).results["sites"] == (
            commercial_site_scan(document.sequence, True)
        )

    def test_the_topology_actually_changes_the_answer(self, document):
        """Without this, the test above would pass whether or not the setting
        arrived: a scan that ignored `circular` would satisfy both calls."""
        linear = commercial_site_scan(document.sequence, False)
        circular = commercial_site_scan(document.sequence, True)
        assert linear != circular, (
            "this fixture no longer distinguishes the two topologies, so the "
            "comparison above has gone vacuous -- choose a sequence with a "
            "recognition site spanning the join"
        )

    def test_gc_is_read_the_same_way_on_both_sides(self):
        """A regression guard for a fix already made.

        `gc_percent` once divided by the unambiguous bases only, so GGGGNNNN
        read as 100% in the workbench and 50% through the services -- the
        docstring in `sequence_utils` records the correction. Both sides now
        round to one decimal, which is the other half of agreeing.
        """
        from cloneone.services.sequence_composition import composition

        ambiguous = "GGGGNNNN"
        # 4 of 8 bases are G, and the four Ns stay in the denominator.
        assert gc_percent(ambiguous) == pytest.approx(50.0)
        assert composition(ambiguous).gc_percent == pytest.approx(gc_percent(ambiguous))
        # And the convention is the one that matters: counting only the
        # unambiguous bases would make this 100% on one side and 50% on the
        # other, which is the defect the docstring records.
        assert composition(ambiguous).ambiguous == 4
