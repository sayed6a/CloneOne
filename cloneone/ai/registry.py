"""Static AI capability registry.

Importing this module never loads a model, reads credentials, contacts a
provider, or transmits project data.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class ModelOption:
    identifier: str
    label: str
    category: str
    purpose: str


BIOLOGICAL_MODELS = (
    ModelOption("evo2", "Evo 2", "biological", "DNA, RNA and genome-sequence assessment"),
    ModelOption("esm", "ESM", "biological", "Protein sequence, structure and function assessment"),
    ModelOption("dnabert2", "DNABERT-2", "biological", "DNA representation and sequence classification"),
    ModelOption("nucleotide-transformer", "Nucleotide Transformer", "biological", "Genomic representation and functional prediction"),
    ModelOption("alphagenome", "AlphaGenome", "biological", "Regulatory and variant-effect prediction"),
    ModelOption("progen2", "ProGen2", "biological", "Protein fitness and sequence assessment"),
)

GENERAL_REVIEWERS = (
    ModelOption("openai", "OpenAI", "reviewer", "Scientific explanation and critical review"),
    ModelOption("claude", "Claude", "reviewer", "Scientific explanation and critical review"),
    ModelOption("deepseek", "DeepSeek", "reviewer", "Scientific explanation and critical review"),
)


def labels(options: tuple[ModelOption, ...]) -> list[str]:
    return [option.label for option in options]
