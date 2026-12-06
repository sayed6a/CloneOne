"""Does the sourcing in the code actually reach the person reading a result?

Phase 1 of the science audit established that CloneOne's biology is
right. This file is about whether it can be *shown* to be right. A
module that cites four papers in its docstring and hands back a bare
float leaves the reader of that float with nothing, and no test in the
project would have noticed.

The test that matters most here is
``test_a_module_that_cites_papers_declares_them``: it reads the source
files looking for citations in prose and fails when a module has them
without a machine-readable declaration. That is what stops the gap
reopening one module at a time.
"""

from __future__ import annotations

import importlib
import inspect
import pkgutil
import re

import pytest

import cloneone.services as services_package
from cloneone.core.contracts import EvidenceRecord, ReferenceRecord
from cloneone.desktop.tools.provenance import (
    PREDICTION_KINDS,
    collect,
    method_lines,
    method_note,
    reference_lines,
)
from cloneone.services.method_sources import SOURCES, MethodProvenance, reference

#: A citation in prose: "Author & Author, Journal 1:2, 1999", "et al.
#: (2004)", a DOI, or a journal name the project cites repeatedly.
CITATION = re.compile(
    r"[A-Z][a-z]+ (?:&|and) [A-Z][a-z]+,? \(?(?:19|20)\d{2}"
    r"|et al\.?,? \(?(?:19|20)\d{2}"
    r"|doi:|PMID"
    r"|Nucleic Acids Res|J Mol Biol|Mol Biol Evol|BMC Bioinformatics",
)

#: Modules that carry citations but are not themselves a method: prose
#: for the user to read, or a catalogue of someone else's rules.
NOT_A_METHOD = {
    # Reading material. The citations are the content, shown to the
    # person directly, not provenance for a number.
    "scientific_guides",
    # Its own structured RuleReference catalogue, per effector rule
    # rather than per method, and the envelope built from it in
    # crispr_design already carries evidence and references.
    "crispr_rules",
    # Parses other programs' output as evidence; the provenance of a
    # result is the file the person imported, not a paper.
    "scientific_evidence",
}


def _service_modules():
    for info in pkgutil.iter_modules(services_package.__path__):
        if info.name.startswith("_"):
            continue
        yield info.name, importlib.import_module(f"cloneone.services.{info.name}")


# -- the catalogue ---------------------------------------------------------


def test_every_catalogue_entry_is_keyed_by_its_own_source_id():
    """Evidence refers to a paper by id; the two must not drift apart."""

    for key, record in SOURCES.items():
        assert record.source_id == key, f"{key} is stored under the wrong key"


def test_every_catalogue_entry_says_what_it_is():
    for key, record in SOURCES.items():
        assert record.title.strip(), f"{key} has no title"
        assert record.citation.strip() or record.url.strip(), (
            f"{key} has neither a citation nor a URL, so a reader cannot find it"
        )


def test_an_uncatalogued_source_id_is_refused():
    with pytest.raises(KeyError, match="not in the method source catalogue"):
        reference("a_paper_nobody_wrote")


def test_a_declaration_with_a_dangling_reference_fails_at_import():
    """Checked when the module loads, not when a screen draws."""

    with pytest.raises(KeyError):
        MethodProvenance(source_ids=("nope",))
    with pytest.raises(KeyError):
        MethodProvenance(
            evidence=(
                EvidenceRecord(
                    kind="direct_sequence_calculation",
                    statement="x",
                    source_id="also_nope",
                ),
            )
        )


# -- the declarations ------------------------------------------------------


def test_at_least_the_audited_modules_declare_their_provenance():
    declared = {name for name, module in _service_modules() if hasattr(module, "PROVENANCE")}
    expected = {
        "nucleic_thermodynamics",
        "sequence_composition",
        "alignment",
        "rna_structure",
        "protein_solubility",
        "protein_aggregation",
        "recombineering",
        "frame_integrity",
    }
    assert expected <= declared, f"lost a declaration: {sorted(expected - declared)}"


def _citing_modules() -> dict[str, dict[str, bool]]:
    """Every service module that cites the literature, and how it ships it.

    There are two legitimate routes. A module that builds a
    :class:`ResultEnvelope` puts its evidence straight on it; a module
    that returns a plain value cannot, and declares ``PROVENANCE``
    instead for its caller to pick up.
    """

    found: dict[str, dict[str, bool]] = {}
    for name, module in _service_modules():
        if name in NOT_A_METHOD or name == "method_sources":
            continue
        try:
            source = inspect.getsource(module)
        except OSError:  # pragma: no cover - a module without a file
            continue
        if not CITATION.search(source):
            continue
        found[name] = {
            "declares": hasattr(module, "PROVENANCE"),
            "evidence": "EvidenceRecord(" in source,
            "references": "ReferenceRecord(" in source,
        }
    return found


def test_a_module_that_cites_papers_ships_those_citations():
    """The regression guard on the whole phase.

    A module whose docstring or comments cite the literature is making a
    scientific claim, and the claim should travel with the result rather
    than stopping at the source file. If a new module cites a paper in
    prose and ships nothing, this fails and names it.
    """

    silent = [
        name
        for name, how in _citing_modules().items()
        if not (how["declares"] or how["evidence"] or how["references"])
    ]
    assert not silent, (
        "these modules cite the literature in prose but ship nothing a "
        "reader of their results can see — they need either a PROVENANCE "
        f"declaration or evidence on the envelope they build: {sorted(silent)}"
    )


#: Modules that ship references but never state what they did to produce
#: a number. A reader gets the paper and not the method. Empty as of the
#: phase-3 pass: ``protein_analysis`` was the last one and now declares
#: its five properties at their own evidence kinds. Kept, with the test
#: below, so the gap cannot reopen quietly.
REFERENCES_WITHOUT_A_METHOD_STATEMENT: set[str] = set()


def test_the_set_of_modules_citing_without_a_method_statement_does_not_grow():
    incomplete = {
        name
        for name, how in _citing_modules().items()
        if how["references"] and not (how["evidence"] or how["declares"])
    }
    new = incomplete - REFERENCES_WITHOUT_A_METHOD_STATEMENT
    assert not new, (
        f"{sorted(new)} ship references but no statement of method; "
        "add an EvidenceRecord or a PROVENANCE declaration"
    )
    fixed = REFERENCES_WITHOUT_A_METHOD_STATEMENT - incomplete
    assert not fixed, (
        f"{sorted(fixed)} now state their method — remove them from "
        "REFERENCES_WITHOUT_A_METHOD_STATEMENT so the ratchet keeps holding"
    )


def test_every_declaration_resolves_and_says_something_useful():
    for name, module in _service_modules():
        provenance = getattr(module, "PROVENANCE", None)
        if provenance is None:
            continue
        assert isinstance(provenance, MethodProvenance), name
        assert provenance.evidence, f"{name} declares references but no evidence"
        # A method can rest on no paper at all: counting how many times a
        # payload occurs in a construct needs no citation, and claiming one
        # would be worse than claiming none. What is required is that any
        # evidence record naming a source has that source catalogued, and
        # that a module citing papers lists them.
        cited = {record.source_id for record in provenance.evidence if record.source_id}
        if cited:
            listed = {record.source_id for record in provenance.references}
            assert cited <= listed, (
                f"{name} cites {sorted(cited - listed)} in its evidence but "
                "does not list them in its references"
            )
        for record in provenance.references:
            assert isinstance(record, ReferenceRecord)
        for record in provenance.evidence:
            assert record.statement.strip(), f"{name} has an evidence record with no statement"
            assert record.limitations.strip(), (
                f"{name}: every method has limits, and a result that states "
                "none invites more confidence than it has earned"
            )


def test_a_prediction_is_labelled_as_one():
    """The modules whose output is inference, not arithmetic."""

    for name in ("rna_structure", "protein_solubility", "protein_aggregation"):
        module = importlib.import_module(f"cloneone.services.{name}")
        kinds = {str(record.kind.value) for record in module.PROVENANCE.evidence}
        assert kinds & PREDICTION_KINDS, f"{name} predicts rather than counts, and must say so"


def test_a_direct_calculation_is_not_labelled_a_prediction():
    module = importlib.import_module("cloneone.services.sequence_composition")
    kinds = {str(record.kind.value) for record in module.PROVENANCE.evidence}
    assert not (kinds & PREDICTION_KINDS), "counting bases is not a prediction"


# -- the renderer ----------------------------------------------------------


def test_the_same_paper_reached_twice_is_cited_once():
    """rna_structure and nucleic_thermodynamics share the Turner NNDB."""

    from cloneone.services import nucleic_thermodynamics, rna_structure

    references, _ = collect(nucleic_thermodynamics, rna_structure)
    ids = [record.source_id for record in references]
    assert len(ids) == len(set(ids)), f"a paper is cited twice: {ids}"
    assert ids.count("nndb_2010") == 1


def test_a_module_with_no_declaration_contributes_nothing_rather_than_failing():
    from cloneone.services import sequence_io

    assert collect(sequence_io) == ([], [])
    assert reference_lines(sequence_io) == ""
    assert method_note("just the text", sequence_io) == "just the text"


def test_nothing_to_cite_adds_nothing_to_the_note():
    assert reference_lines() == ""
    assert method_lines() == ""
    assert method_note("a tool") == "a tool"


def test_an_envelope_is_accepted_as_a_source():
    from cloneone.services.method_sources import references as catalogue

    class Envelope:
        references = catalogue("santalucia_hicks_2004")
        evidence = ()

    rendered = reference_lines(Envelope())
    assert "References" in rendered
    assert "SantaLucia" in rendered


def test_a_licence_obligation_is_carried_into_the_note():
    """The thermodynamic tables come from MIT-licensed seqfold, and the
    licence requires the notice to travel with them."""

    from cloneone.services import nucleic_thermodynamics

    rendered = reference_lines(nucleic_thermodynamics)
    assert "MIT" in rendered
    assert "Lattice Automation" in rendered


def test_a_prediction_and_a_calculation_read_differently():
    from cloneone.services import protein_solubility, sequence_composition

    assert "<b>Prediction:</b>" in method_lines(protein_solubility)
    assert "<b>Calculated:</b>" in method_lines(sequence_composition)
    assert "<b>Prediction:</b>" not in method_lines(sequence_composition)


def test_limitations_reach_the_note():
    from cloneone.services import protein_solubility

    rendered = method_lines(protein_solubility)
    assert "Limits:" in rendered
    assert "12,216" in rendered or "E. coli" in rendered


def test_markup_in_a_record_is_escaped():
    """A title is data; it must not be able to inject markup."""

    hostile = ReferenceRecord(
        source_id="x",
        title="<script>alert(1)</script>",
        citation="a & b",
    )
    rendered = reference_lines([hostile])
    assert "<script>" not in rendered
    assert "&lt;script&gt;" in rendered
    assert "a &amp; b" in rendered


# -- parameter tables ------------------------------------------------------
#
# The prose ratchet above only sees modules that cite something. A module
# that carries a published parameter table and cites nobody is invisible
# to it, which is how the Kyte-Doolittle hydropathy scale sat unattributed
# in protein_profiling: the references it did carry pointed at the tools it
# deliberately does not reproduce, not at the scale it uses.

#: A dict literal keyed by single-letter residues with float values: a
#: per-residue scale somebody published and measured.
RESIDUE_SCALE = re.compile(r'"[ACDEFGHIKLMNPQRSTVWY]": -?[0-9]+\.[0-9]+')

#: How many such entries make it a scale rather than a coincidence.
SCALE_SIZE = 15


def _modules_with_a_residue_scale() -> dict[str, int]:
    found = {}
    for name, module in _service_modules():
        if name == "method_sources":
            continue
        try:
            source = inspect.getsource(module)
        except OSError:  # pragma: no cover - a module without a file
            continue
        hits = len(RESIDUE_SCALE.findall(source))
        if hits >= SCALE_SIZE:
            found[name] = hits
    return found


def test_the_scan_finds_the_known_residue_scales():
    """A guard on the test, not the code: if this stops matching, the
    test below has quietly stopped checking anything."""

    found = _modules_with_a_residue_scale()
    assert set(found) >= {
        "protein_aggregation",
        "protein_profiling",
        "protein_solubility",
    }, f"the residue-scale scan has stopped finding the known tables: {found}"


def test_a_module_carrying_a_published_residue_scale_says_whose_it_is():
    """Twenty measured numbers are somebody's work, cited or not."""

    unattributed = [
        name
        for name in _modules_with_a_residue_scale()
        if not hasattr(importlib.import_module(f"cloneone.services.{name}"), "PROVENANCE")
    ]
    assert not unattributed, (
        f"{sorted(unattributed)} carry a per-residue parameter scale of at "
        f"least {SCALE_SIZE} measured values and declare no provenance for it"
    )


def test_the_hydropathy_scale_is_attributed_to_kyte_and_doolittle():
    """It is their table, value for value; the module now says so."""

    from Bio.SeqUtils.ProtParamData import kd

    from cloneone.services.protein_profiling import HYDROPATHY, PROVENANCE

    assert HYDROPATHY == kd, "this is the Kyte-Doolittle scale and must stay it"
    assert "kyte_doolittle_1982" in {record.source_id for record in PROVENANCE.references}


def test_the_half_life_is_not_presented_as_a_calculation():
    """It is a lookup of other proteins' measured half-lives, keyed on one
    residue. Labelling it a calculation would be the most misleading thing
    on the protein screen."""

    from cloneone.services.protein_analysis import PROVENANCE

    half_life = next(record for record in PROVENANCE.evidence if "half-life" in record.statement)
    assert str(half_life.kind.value) in PREDICTION_KINDS
    assert "N-terminal residue" in half_life.method
    assert "not a measurement or a calculation of this one" in half_life.limitations
