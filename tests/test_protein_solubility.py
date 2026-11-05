"""The published solubility models CloneOne computes, checked against their papers."""

import pytest

from cloneone.services.protein_solubility import (
    CHARGE_COEFFICIENT,
    CHARGE_OFFSET,
    DISCRIMINANT_1991,
    DISCRIMINANT_1999,
    TURN_COEFFICIENT,
    composition_indicators,
    wilkinson_harrison,
)

# Idicula-Thomas & Balaji (2005) restate the revised model as
#   CV = 15.43 x (N+G+P+S)/n - 29.56 x |((R+K)-(D+E))/n - 0.03|, CV' = 1.71.
ALBUMIN = (
    "MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAK"
)


def _by_hand(sequence: str) -> float:
    n = len(sequence)
    turn = sum(sequence.count(r) for r in "NGPS") / n
    charge = (sum(sequence.count(r) for r in "RK") - sum(sequence.count(r) for r in "DE")) / n
    return TURN_COEFFICIENT * turn - CHARGE_COEFFICIENT * abs(charge - CHARGE_OFFSET)


def test_the_canonical_variable_is_the_published_formula():
    call = wilkinson_harrison(ALBUMIN)
    assert call.canonical_variable == pytest.approx(_by_hand(ALBUMIN))
    assert call.discriminant == DISCRIMINANT_1999 == 1.71
    assert call.margin == pytest.approx(call.canonical_variable - 1.71)


def test_a_turn_rich_sequence_is_called_insoluble_and_a_charged_one_soluble():
    turn_rich = "NGPS" * 25
    charged = "RKDE" * 12 + "RKRK" * 6
    assert wilkinson_harrison(turn_rich).prediction == "Predicted insoluble"
    assert wilkinson_harrison(turn_rich).margin > 0
    assert wilkinson_harrison(charged).prediction == "Predicted soluble"
    assert wilkinson_harrison(charged).margin < 0


def test_the_sign_convention_follows_the_paper():
    # CV above the discriminant predicts insoluble; below predicts soluble.
    turn_only = wilkinson_harrison("NGPS" * 10)
    assert turn_only.canonical_variable == pytest.approx(TURN_COEFFICIENT * 1.0 - CHARGE_COEFFICIENT * CHARGE_OFFSET)
    assert turn_only.margin > 0 and turn_only.prediction == "Predicted insoluble"


def test_the_1991_discriminant_can_be_asked_for():
    revised = wilkinson_harrison(ALBUMIN)
    original = wilkinson_harrison(ALBUMIN, discriminant=DISCRIMINANT_1991)
    assert original.canonical_variable == revised.canonical_variable
    assert original.discriminant == 1.15
    assert original.margin == pytest.approx(revised.margin + (1.71 - 1.15))


def test_every_term_of_the_calculation_is_shown():
    rows = wilkinson_harrison(ALBUMIN).rows()
    assert [row["Term"] for row in rows] == [
        "Turn-forming residues (N, G, P, S)",
        "Charge average ((R+K) - (D+E)) / n",
        "Canonical variable (CV)",
        "CV - discriminant",
    ]
    assert "15.43" in rows[0]["Basis"] and "29.56" in rows[1]["Basis"]
    assert "1.71" in rows[3]["Basis"]


def test_a_sequence_it_cannot_judge_is_refused_not_guessed():
    with pytest.raises(ValueError, match="Enter a protein sequence"):
        wilkinson_harrison("   ")
    with pytest.raises(ValueError, match="20 standard amino acids"):
        wilkinson_harrison("MKWVTXZ")
    assert wilkinson_harrison(ALBUMIN + "*").length == len(ALBUMIN)


def test_the_composition_indicators_are_the_measures_protein_sol_combines():
    rows = composition_indicators(ALBUMIN)
    names = [row["Feature"] for row in rows]
    assert names == [
        "Length",
        "Histidine (H)",
        "Leucine (L)",
        "Valine (V)",
        "K - R",
        "D + E",
        "F + W + Y",
        "Absolute charge average",
        "Sequence entropy",
    ]
    aromatic = next(row for row in rows if row["Feature"] == "F + W + Y")
    assert aromatic["Value"] == pytest.approx(
        sum(ALBUMIN.count(r) for r in "FWY") / len(ALBUMIN), abs=1e-4
    )
    entropy = next(row for row in rows if row["Feature"] == "Sequence entropy")
    assert 0 < entropy["Value"] <= 1
    assert composition_indicators("") == []


# --- Solubility-Weighted Index ------------------------------------------------


def test_the_swi_weights_are_the_published_ones():
    from cloneone.services.protein_solubility import (
        SWI_LOGISTIC_A,
        SWI_LOGISTIC_B,
        SWI_WEIGHTS,
    )

    assert len(SWI_WEIGHTS) == 20
    assert SWI_WEIGHTS["E"] == pytest.approx(0.9876987431418378)
    assert SWI_WEIGHTS["C"] == pytest.approx(0.5208088354857734)
    # The most and least solubility-favouring residues in the published scale.
    assert max(SWI_WEIGHTS, key=SWI_WEIGHTS.get) == "E"
    assert min(SWI_WEIGHTS, key=SWI_WEIGHTS.get) == "C"
    assert (SWI_LOGISTIC_A, SWI_LOGISTIC_B) == (81.0581, -62.7775)


def test_swi_is_the_mean_of_the_weights_and_its_logistic_probability():
    import math

    from cloneone.services.protein_solubility import (
        SWI_LOGISTIC_A,
        SWI_LOGISTIC_B,
        SWI_WEIGHTS,
        solubility_weighted_index,
    )

    result = solubility_weighted_index(ALBUMIN)
    expected = sum(SWI_WEIGHTS[r] for r in ALBUMIN) / len(ALBUMIN)
    assert result.index == pytest.approx(expected)
    assert result.probability == pytest.approx(
        1 / (1 + math.exp(-(SWI_LOGISTIC_A * expected + SWI_LOGISTIC_B)))
    )
    assert 0 < result.probability < 1


def test_a_charged_protein_scores_above_a_hydrophobic_one():
    from cloneone.services.protein_solubility import solubility_weighted_index

    charged = solubility_weighted_index("EKEKEKEKEKEKEKEKEKEK")
    hydrophobic = solubility_weighted_index("CFCFCFCFCFCFCFCFCFCF")
    assert charged.index > hydrophobic.index
    assert charged.probability > hydrophobic.probability


def test_selenocysteine_is_read_as_cysteine_as_the_reference_does():
    from cloneone.services.protein_solubility import solubility_weighted_index

    assert solubility_weighted_index("MKUWV").index == pytest.approx(
        solubility_weighted_index("MKCWV").index
    )


def test_swi_refuses_what_it_cannot_score():
    from cloneone.services.protein_solubility import solubility_weighted_index

    with pytest.raises(ValueError, match="Enter a protein sequence"):
        solubility_weighted_index("  ")
    with pytest.raises(ValueError, match="20 standard amino acids"):
        solubility_weighted_index("MKWVTX")


def test_the_swi_rows_show_the_formula():
    from cloneone.services.protein_solubility import solubility_weighted_index

    rows = solubility_weighted_index(ALBUMIN).rows()
    assert [row["Measure"] for row in rows] == [
        "Solubility-Weighted Index (SWI)",
        "Probability of solubility",
    ]
    assert "81.0581" in rows[1]["Basis"]
