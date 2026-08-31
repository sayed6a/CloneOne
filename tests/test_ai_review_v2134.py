import pytest

from cloneone.ai import (
    BIOLOGICAL_MODELS,
    GENERAL_REVIEWERS,
    ReviewRequestError,
    build_review_request,
)


def test_ai_registry_contains_agreed_specialist_and_general_options():
    assert [model.label for model in BIOLOGICAL_MODELS] == [
        "Evo 2",
        "ESM",
        "DNABERT-2",
        "Nucleotide Transformer",
        "AlphaGenome",
        "ProGen2",
    ]
    assert [model.label for model in GENERAL_REVIEWERS] == ["OpenAI", "Claude", "DeepSeek"]


@pytest.mark.parametrize(
    "overrides",
    [
        {"tasks":[]},
        {"biological_models":[],"general_reviewers":[]},
        {"data_level":None},
        {"consent":False},
    ],
)
def test_request_preview_requires_every_manual_choice(overrides):
    values={
        "tasks":["Genomic sequence assessment"],
        "biological_models":["Evo 2"],
        "general_reviewers":[],
        "reviewer_model_ids":{},
        "data_level":"Calculated results only",
        "content":"No sequence included",
        "consent":True,
    }
    values.update(overrides)
    with pytest.raises(ReviewRequestError):
        build_review_request(**values)


def test_general_reviewer_requires_manually_entered_model_identifier():
    with pytest.raises(ReviewRequestError,match="OpenAI"):
        build_review_request(
            tasks=["Scientific explanation or report"],
            biological_models=[],
            general_reviewers=["OpenAI"],
            reviewer_model_ids={"OpenAI":""},
            data_level="Calculated results only",
            content="summary",
            consent=True,
        )


def test_valid_request_is_preview_only():
    request=build_review_request(
        tasks=["Genomic sequence assessment"],
        biological_models=["Evo 2"],
        general_reviewers=["Claude"],
        reviewer_model_ids={"Claude":"user-selected-model"},
        data_level="Selected sequence region",
        content="ATGC",
        consent=True,
    )
    assert request["execution"] == "preview_only"
    assert request["general_reviewers"] == {"Claude":"user-selected-model"}
    assert request["content"] == "ATGC"
