"""Where a tool's numbers came from, rendered for the method note.

Six tool screens each carried their own copy of a function that turned an
envelope's references into a list of links, and four of those copies were
byte-identical. The rest of the screens showed nothing, because the
science they call sits in a module that hands back a plain value and has
no envelope to carry references on.

Both are handled here. A source may be:

* a :class:`ResultEnvelope`, which carries ``evidence`` and ``references``;
* a :class:`MethodProvenance`, which a computation module declares about
  itself;
* a module that declares ``PROVENANCE``;
* any iterable of :class:`ReferenceRecord`.

so a screen can cite the service it called and the libraries underneath it
in one call, without knowing which of them happens to build an envelope.
"""

from __future__ import annotations

from collections.abc import Iterable
from html import escape

from cloneone.core.contracts import EvidenceRecord, ReferenceRecord
from cloneone.services.method_sources import MethodProvenance

#: Evidence kinds that are inference rather than arithmetic. A screen
#: showing one of these should say so: a predicted value and a counted one
#: must not look alike.
PREDICTION_KINDS = frozenset(
    {
        "model_based_prediction",
        "motif_based_prediction",
        "ai_assisted_recommendation",
    }
)


def _records(source: object) -> tuple[list[ReferenceRecord], list[EvidenceRecord]]:
    """References and evidence out of whatever was handed in."""

    if source is None:
        return [], []
    declared = getattr(source, "PROVENANCE", None)
    if isinstance(declared, MethodProvenance):
        return declared.references, list(declared.evidence)
    references = getattr(source, "references", None)
    if references is not None and not callable(references):
        evidence = getattr(source, "evidence", None) or ()
        return list(references), list(evidence)
    if isinstance(source, Iterable):
        items = list(source)
        return (
            [item for item in items if isinstance(item, ReferenceRecord)],
            [item for item in items if isinstance(item, EvidenceRecord)],
        )
    return [], []


def collect(*sources: object) -> tuple[list[ReferenceRecord], list[EvidenceRecord]]:
    """Everything these sources cite, in order, without repeats.

    The same paper reached through two modules is one reference, which is
    the point of the shared catalogue: it is deduplicated on
    ``source_id``, so a screen citing both a service and the library
    underneath it does not print Turner twice.
    """

    references: list[ReferenceRecord] = []
    evidence: list[EvidenceRecord] = []
    seen_references: set[tuple[str, str]] = set()
    seen_evidence: set[tuple[str, str]] = set()
    for source in sources:
        found_references, found_evidence = _records(source)
        for record in found_references:
            key = (record.source_id, record.title)
            if key not in seen_references:
                seen_references.add(key)
                references.append(record)
        for record in found_evidence:
            key = (str(record.kind), record.statement)
            if key not in seen_evidence:
                seen_evidence.add(key)
                evidence.append(record)
    return references, evidence


def reference_lines(*sources: object) -> str:
    """The References block for a method note, or nothing to add."""

    references, _ = collect(*sources)
    if not references:
        return ""
    items = []
    for record in references:
        label = escape(record.title or record.source_id)
        shown = f"<a href='{escape(record.url)}'>{label}</a>" if record.url else label
        detail = escape(record.citation) if record.citation else ""
        line = f"<br>&bull; {shown}"
        if detail:
            line += f" — {detail}"
        if record.licence:
            line += f" <i>({escape(record.licence)})</i>"
        items.append(line)
    return "<br><br><b>References</b>" + "".join(items)


def method_lines(*sources: object) -> str:
    """How each number was arrived at, and what it does not establish.

    Calculation and prediction are labelled differently on purpose. A
    melting temperature counted from a table and a solubility read off a
    fitted logistic are both numbers on the same screen, and a reader has
    no way to tell them apart unless the screen says which is which.
    """

    _, evidence = collect(*sources)
    if not evidence:
        return ""
    items = []
    for record in evidence:
        kind = str(getattr(record.kind, "value", record.kind))
        label = "Prediction" if kind in PREDICTION_KINDS else "Calculated"
        line = f"<br>&bull; <b>{label}:</b> {escape(record.statement)}"
        if record.method:
            line += f"<br>&nbsp;&nbsp;&nbsp;Method: {escape(record.method)}"
        if record.limitations:
            line += f"<br>&nbsp;&nbsp;&nbsp;Limits: {escape(record.limitations)}"
        items.append(line)
    return "<br><br><b>How this was arrived at</b>" + "".join(items)


def method_note(text: str, *sources: object) -> str:
    """A tool's own description, then its methods, then its references."""

    return f"{text}{method_lines(*sources)}{reference_lines(*sources)}"
