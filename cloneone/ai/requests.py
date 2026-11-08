"""Validated request previews for optional AI review.

Version 2.13.4 intentionally creates previews only. Provider adapters can later
consume this stable schema, but no function in this module performs network I/O.
"""

from __future__ import annotations

from collections.abc import Iterable
from datetime import UTC, datetime


class ReviewRequestError(ValueError):
    """Raised when explicit user choices required for AI review are missing."""


DATA_LEVELS = (
    "Calculated results only",
    "Anonymized sequence summary",
    "Selected sequence region",
    "Full sequence",
)

# The review tasks a person may ask for. Both the web page and CloneOne for
# Mac offer this list, so neither can drift from the other.
REVIEW_TASKS = (
    "Genomic sequence assessment",
    "Protein sequence assessment",
    "Cloning-strategy review",
    "Codon-optimization review",
    "Mutation-effect assessment",
    "Construct annotation review",
    "Alignment interpretation",
    "Scientific explanation or report",
)


def _selected(values: Iterable[str] | None) -> list[str]:
    return [str(value).strip() for value in (values or []) if str(value).strip()]


def build_review_request(
    *,
    tasks: Iterable[str] | None,
    biological_models: Iterable[str] | None,
    general_reviewers: Iterable[str] | None,
    reviewer_model_ids: dict[str, str] | None,
    data_level: str | None,
    content: str,
    consent: bool,
) -> dict:
    """Build an auditable request preview after explicit user confirmation."""
    selected_tasks = _selected(tasks)
    selected_biology = _selected(biological_models)
    selected_reviewers = _selected(general_reviewers)
    if not selected_tasks:
        raise ReviewRequestError("Select at least one review task.")
    if not selected_biology and not selected_reviewers:
        raise ReviewRequestError("Select at least one biological model or general AI reviewer.")
    if data_level not in DATA_LEVELS:
        raise ReviewRequestError("Select the data-sharing level.")
    if not consent:
        raise ReviewRequestError("Confirm the data-sharing preview before continuing.")

    model_ids = {
        provider: str((reviewer_model_ids or {}).get(provider, "")).strip()
        for provider in selected_reviewers
    }
    missing = [provider for provider, model_id in model_ids.items() if not model_id]
    if missing:
        raise ReviewRequestError(
            "Enter a model identifier for: " + ", ".join(missing) + "."
        )

    return {
        "schema_version": "1.0",
        "created_at": datetime.now(UTC).isoformat(),
        "execution": "preview_only",
        "evidence_policy": "Scientific finding statuses are immutable inputs. AI prose cannot upgrade absent, failed, unverified or unrun evidence to PASS; return suggestions separately and cite the original finding identifiers.",
        "tasks": selected_tasks,
        "biological_models": selected_biology,
        "general_reviewers": model_ids,
        "data_level": data_level,
        "content": str(content or "").strip(),
        "notice": "AI review is advisory and is not experimental validation.",
    }
