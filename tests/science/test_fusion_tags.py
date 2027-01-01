"""The fusion tag table, and the arithmetic over a tagged construct.

Two different kinds of claim are checked here, and they need different
evidence.

**The table is curated data.** Its correctness is a question about sources, not
about code, so what the tests can hold is the shape of the curation: that every
entry resolves to a reference in the catalogue, that a tag either carries a
verified sequence or states why it does not, and that nothing in the table is
silently incomplete. The residues themselves were checked against the primary
records cited in the module docstring; a test cannot re-check them without
transcribing the same values a second time, which would only compare the module
with itself.

**The arithmetic is computation**, and it is anchored properly:

* Fusion mass is checked against the sum of its parts less one water per
  peptide bond, which is independent of how `calculate_protein_properties`
  reaches its answer.
* The extinction coefficient is checked residue by residue: His6 contributes no
  aromatic and must leave it unchanged, Strep-tag II contributes exactly one
  tryptophan and must raise it by 5500 M^-1 cm^-1.
* The scar is checked at both termini, because the same protease leaves
  different residues depending on which end the tag was on, and that asymmetry
  is the easiest thing in this module to get backwards.
"""

from __future__ import annotations

import pytest

from cloneone.services.fusion_tags import (
    PROTEASES,
    PROVENANCE,
    TAGS,
    FusionTag,
    Protease,
    build_fusion,
    fusion_forms,
    protease_rows,
    tag_rows,
    tag_sequence,
)
from cloneone.services.method_sources import reference

# One water is lost for each peptide bond formed when two chains are joined.
WATER_DA = 18.01528

# Gill & von Hippel (1989), as used by tests/science/test_protein_properties_ground_truth.py.
TRYPTOPHAN_280 = 5500
TYROSINE_280 = 1490

# A real, unremarkable protein sequence to tag. Thermus thermophilus-like
# fragment used only as a substrate for the arithmetic; nothing here depends on
# its identity.
PROTEIN = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"


@pytest.fixture(params=sorted(TAGS))
def tag(request) -> FusionTag:
    return TAGS[request.param]


@pytest.fixture(params=sorted(PROTEASES))
def protease(request) -> Protease:
    return PROTEASES[request.param]


# -- the curation -----------------------------------------------------------


def test_every_tag_cites_a_reference_that_resolves(tag):
    """A dangling source_id would make the table's provenance decorative."""

    assert tag.source_id
    assert reference(tag.source_id).citation


def test_every_protease_cites_a_reference_that_resolves(protease):
    assert protease.source_id
    assert reference(protease.source_id).citation


def test_a_tag_either_carries_a_sequence_or_says_why_not(tag):
    """Never both, and never neither: that is what makes `None` readable."""

    if tag.sequence is None:
        assert tag.sequence_absent_reason
        assert tag.length_aa is None
    else:
        assert not tag.sequence_absent_reason
        assert tag.length_aa == len(tag.sequence)


def test_the_table_holds_tags_whose_sequences_were_verified():
    """The six short tags checked against primary records, with their residues.

    Transcribed here a second time on purpose. If either copy is edited the
    test fails, which is the only protection a curated table can have against a
    silent one-residue change.
    """

    assert TAGS["his6"].sequence == "HHHHHH"
    assert TAGS["flag"].sequence == "DYKDDDDK"
    assert TAGS["ha"].sequence == "YPYDVPDYA"
    assert TAGS["myc"].sequence == "EQKLISEEDL"
    assert TAGS["v5"].sequence == "GKPIPNPLLGLDST"
    assert TAGS["strep_ii"].sequence == "WSHPQFEK"


def test_three_x_flag_is_absent_on_purpose():
    """Two vendor sources disagree on its length, so it is not shipped.

    Written as a test so that adding it later is a deliberate act that has to
    delete this, rather than a gap someone fills from memory.
    """

    assert "3xflag" not in TAGS
    assert not any("3x" in tag_id for tag_id in TAGS)


def test_the_large_partners_carry_no_sequence():
    for tag_id in ("gst_sj26", "mbp_male", "sumo_smt3", "trx_a"):
        assert TAGS[tag_id].sequence is None
        assert "supply" in TAGS[tag_id].sequence_absent_reason.lower()


def test_a_tag_with_no_sequence_and_no_reason_is_refused():
    with pytest.raises(ValueError, match="must say why"):
        FusionTag(
            tag_id="mystery",
            name="Mystery",
            category="affinity",
            sequence=None,
            source_id="waugh_2011",
            purification="-",
            typical_terminus=("N",),
            notes="",
        )


def test_a_tag_cannot_both_have_a_sequence_and_excuse_its_absence():
    with pytest.raises(ValueError, match="must not also explain"):
        FusionTag(
            tag_id="contradiction",
            name="Contradiction",
            category="affinity",
            sequence="HHHHHH",
            sequence_absent_reason="not bundled",
            source_id="waugh_2011",
            purification="-",
            typical_terminus=("N",),
            notes="",
        )


def test_a_protease_motif_must_contain_its_cut_position():
    with pytest.raises(ValueError, match="outside motif"):
        Protease(
            protease_id="impossible",
            name="Impossible",
            motif="ENLYFQ",
            cut_after=9,
            source_id="waugh_2011",
            notes="",
        )


# -- the scar ---------------------------------------------------------------


def test_the_recognition_sites_are_the_published_ones():
    """Transcribed a second time, as for the tags."""

    assert (PROTEASES["tev"].motif, PROTEASES["tev"].cut_after) == ("ENLYFQG", 6)
    assert (PROTEASES["hrv_3c"].motif, PROTEASES["hrv_3c"].cut_after) == ("LEVLFQGP", 6)
    assert (PROTEASES["thrombin"].motif, PROTEASES["thrombin"].cut_after) == ("LVPRGS", 4)
    assert (PROTEASES["factor_xa"].motif, PROTEASES["factor_xa"].cut_after) == ("IEGR", 4)
    assert (
        PROTEASES["enteropeptidase"].motif,
        PROTEASES["enteropeptidase"].cut_after,
    ) == ("DDDDK", 5)


def test_the_scar_differs_between_the_two_termini():
    """The asymmetry this module exists to get right.

    TEV leaves one glycine on an N-terminally tagged protein and six residues
    on a C-terminally tagged one, which is a reason to put it at the N
    terminus. A test that only checked one terminus would pass with the two
    halves of the motif swapped.
    """

    tev = PROTEASES["tev"]
    assert tev.scar("N") == "G"
    assert tev.scar("C") == "ENLYFQ"
    assert PROTEASES["hrv_3c"].scar("N") == "GP"
    assert PROTEASES["hrv_3c"].scar("C") == "LEVLFQ"
    assert PROTEASES["thrombin"].scar("N") == "GS"
    assert PROTEASES["thrombin"].scar("C") == "LVPR"


def test_the_two_scars_reconstruct_the_whole_motif(protease):
    """Nothing is lost or duplicated at the cut."""

    if protease.motif is None:
        pytest.skip("no linear motif")
    assert protease.scar("C") + protease.scar("N") == protease.motif


def test_the_c_terminal_cutters_leave_nothing_on_an_n_terminal_tag():
    """Factor Xa and enteropeptidase cut at the end of their motifs."""

    assert PROTEASES["factor_xa"].scar("N") == ""
    assert PROTEASES["enteropeptidase"].scar("N") == ""


def test_sumo_protease_has_no_motif_and_refuses_to_be_placed():
    ulp1 = PROTEASES["ulp1"]
    assert ulp1.motif is None
    assert ulp1.cut_after is None
    assert "folded SUMO domain" in ulp1.motif_absent_reason
    with pytest.raises(ValueError, match="no linear recognition motif"):
        ulp1.scar("N")
    with pytest.raises(ValueError, match="cannot be placed as a sequence"):
        build_fusion(PROTEIN, "his6", protease_id="ulp1")


# -- construct arithmetic ---------------------------------------------------


def test_the_fusion_is_its_parts_in_the_order_the_terminus_implies():
    at_n = build_fusion(PROTEIN, "his6", terminus="N", protease_id="tev")
    assert at_n["fusion_sequence"] == "HHHHHH" + "ENLYFQG" + PROTEIN
    at_c = build_fusion(PROTEIN, "his6", terminus="C", protease_id="tev")
    assert at_c["fusion_sequence"] == PROTEIN + "ENLYFQG" + "HHHHHH"


def test_a_linker_sits_between_the_tag_and_the_cleavage_site():
    built = build_fusion(PROTEIN, "his6", protease_id="tev", linker="GGGS")
    assert built["fusion_sequence"] == "HHHHHH" + "GGGS" + "ENLYFQG" + PROTEIN
    assert built["added_residues"] == 6 + 4 + 7


def test_the_cleaved_product_is_the_native_protein_plus_the_scar():
    at_n = build_fusion(PROTEIN, "his6", terminus="N", protease_id="tev")
    assert at_n["cleaved_sequence"] == "G" + PROTEIN
    assert at_n["residues_left_after_cleavage"] == 1
    at_c = build_fusion(PROTEIN, "his6", terminus="C", protease_id="tev")
    assert at_c["cleaved_sequence"] == PROTEIN + "ENLYFQ"
    assert at_c["residues_left_after_cleavage"] == 6


def test_a_scarless_protease_returns_the_native_sequence_exactly():
    built = build_fusion(PROTEIN, "flag", protease_id="enteropeptidase")
    assert built["cleaved_sequence"] == PROTEIN
    assert built["residues_left_after_cleavage"] == 0


def test_without_a_protease_there_is_no_cleaved_form():
    built = build_fusion(PROTEIN, "his6")
    assert built["cleaved_sequence"] is None
    assert built["scar"] is None
    assert built["recognition_motif"] is None


def test_the_fusion_mass_is_the_sum_of_the_parts_less_one_water_per_bond():
    """An anchor outside `calculate_protein_properties`' own route to the number.

    Joining two chains forms one peptide bond and loses one water, so a fusion
    of three pieces weighs the sum of the three less two waters. Checked to
    0.01 Da over a 46-residue construct.
    """

    forms = fusion_forms(PROTEIN, "his6", protease_id="tev")
    from cloneone.services.protein_analysis import calculate_protein_properties

    pieces = ("HHHHHH", "ENLYFQG", PROTEIN)
    masses = [calculate_protein_properties(piece)["molecular_weight_da"] for piece in pieces]
    expected = sum(masses) - WATER_DA * (len(pieces) - 1)
    assert forms["properties"]["fusion"]["molecular_weight_da"] == pytest.approx(
        expected, abs=0.01
    )


def test_a_histidine_tag_does_not_change_the_extinction_coefficient():
    """His6 contributes no W, Y or C, so A280 quantification is no easier.

    The module's own note says this; the test holds it to the number. Without
    the protease site, because the TEV site contributes a tyrosine of its own.
    """

    forms = fusion_forms(PROTEIN, "his6")
    native = forms["properties"]["native"]
    fusion = forms["properties"]["fusion"]
    assert (
        fusion["extinction_coefficient_reduced_molar"]
        == native["extinction_coefficient_reduced_molar"]
    )


def test_strep_tag_ii_adds_exactly_one_tryptophans_worth_of_absorbance():
    forms = fusion_forms(PROTEIN, "strep_ii")
    native = forms["properties"]["native"]
    fusion = forms["properties"]["fusion"]
    assert (
        fusion["extinction_coefficient_reduced_molar"]
        - native["extinction_coefficient_reduced_molar"]
        == TRYPTOPHAN_280
    )


def test_the_tev_site_contributes_a_tyrosine_the_tag_does_not():
    """Why the His6 test above excludes the protease site.

    ENLYFQG carries one tyrosine, so a His6-TEV construct absorbs more at 280
    nm than the protein alone even though the tag itself adds nothing.
    """

    forms = fusion_forms(PROTEIN, "his6", protease_id="tev")
    native = forms["properties"]["native"]
    fusion = forms["properties"]["fusion"]
    assert (
        fusion["extinction_coefficient_reduced_molar"]
        - native["extinction_coefficient_reduced_molar"]
        == TYROSINE_280
    )


def test_the_mass_the_tag_adds_is_reported_and_positive():
    forms = fusion_forms(PROTEIN, "his6", protease_id="tev")
    native = forms["properties"]["native"]["molecular_weight_da"]
    fusion = forms["properties"]["fusion"]["molecular_weight_da"]
    assert forms["deltas"]["mass_da_added_by_tag"] == pytest.approx(fusion - native, abs=1e-6)
    assert forms["deltas"]["mass_da_added_by_tag"] > 0


def test_every_form_is_given_full_properties():
    forms = fusion_forms(PROTEIN, "his6", protease_id="tev")
    assert set(forms["properties"]) == {"native", "fusion", "cleaved"}
    for properties in forms["properties"].values():
        assert properties["status"] == "Calculated"
        assert properties["theoretical_pi"] is not None
        assert properties["net_charge_curve"]


def test_the_cleaved_form_reads_its_n_terminus_from_the_scar():
    """The scar becomes the new N-terminus, which is what the N-end rule reads.

    A TEV-cleaved product starts with glycine whatever the native protein
    started with, so the half-life is now read from glycine.

    **It does not follow that the number changes, and the first version of this
    test wrongly asserted that it would.** Every scarring protease in this table
    leaves glycine at P1' -- that is what makes the site efficient -- and
    glycine and methionine are both stabilising, with identical entries in all
    three N-end-rule contexts. So for a TEV, 3C or thrombin construct the
    reported half-life is unchanged, and factor Xa and enteropeptidase leave the
    native N-terminus in place. The mechanism is real and its effect here is
    nil, which is worth stating rather than hiding behind an assertion that the
    residue moved.
    """

    at_n = fusion_forms(PROTEIN, "his6", protease_id="tev")
    assert at_n["properties"]["native"]["n_terminal_residue"] == "M"
    assert at_n["properties"]["cleaved"]["n_terminal_residue"] == "G"
    assert (
        at_n["properties"]["cleaved"]["estimated_half_life"]
        == at_n["properties"]["native"]["estimated_half_life"]
    )

    # A C-terminal tag appends the scar, so the N-terminus is untouched.
    at_c = fusion_forms(PROTEIN, "his6", terminus="C", protease_id="tev")
    assert at_c["properties"]["cleaved"]["n_terminal_residue"] == "M"


def test_every_scarring_protease_here_leaves_glycine_first():
    """The reason the test above finds no change, held as its own statement."""

    scars = {
        protease_id: protease.scar("N")
        for protease_id, protease in PROTEASES.items()
        if protease.motif is not None
    }
    assert {scar[0] for scar in scars.values() if scar} == {"G"}


# -- refusals ---------------------------------------------------------------


def test_a_partner_without_a_bundled_sequence_must_be_supplied():
    with pytest.raises(ValueError, match="no bundled sequence"):
        build_fusion(PROTEIN, "mbp_male")
    built = build_fusion(PROTEIN, "mbp_male", partner_sequence="MKIEEGKLVIWINGDKGYNGL")
    assert built["fusion_sequence"].startswith("MKIEEGKLVIWINGDKGYNGL")
    assert built["tag_sequence_supplied_by_caller"] is True


def test_a_curated_sequence_cannot_be_quietly_replaced():
    """Supplying one would swap a sourced value for an unsourced one."""

    with pytest.raises(ValueError, match="curated sequence"):
        tag_sequence("his6", "HHHHHHHHHHHH")


def test_non_standard_residues_are_refused_everywhere():
    with pytest.raises(ValueError, match="non-standard residues"):
        build_fusion("MKTAYIAXQRQ", "his6")
    with pytest.raises(ValueError, match="non-standard residues"):
        build_fusion(PROTEIN, "his6", linker="GGZS")
    with pytest.raises(ValueError, match="non-standard residues"):
        build_fusion(PROTEIN, "mbp_male", partner_sequence="MKIEEBKL")


def test_unknown_identifiers_and_termini_are_refused():
    with pytest.raises(KeyError):
        build_fusion(PROTEIN, "no_such_tag")
    with pytest.raises(KeyError):
        build_fusion(PROTEIN, "his6", protease_id="no_such_protease")
    with pytest.raises(ValueError, match="unknown terminus"):
        build_fusion(PROTEIN, "his6", terminus="middle")


def test_an_empty_protein_is_refused():
    with pytest.raises(ValueError, match="is empty"):
        build_fusion("   ", "his6")


# -- presentation and provenance --------------------------------------------


def test_the_rows_cover_every_entry_without_inventing_a_value():
    rows = tag_rows()
    assert len(rows) == len(TAGS)
    unbundled = [row for row in rows if row["Sequence"] == "not bundled"]
    assert len(unbundled) == 4
    assert all(row["Length (aa)"] == "" for row in unbundled)

    protease_table = protease_rows()
    assert len(protease_table) == len(PROTEASES)
    sumo_row = next(row for row in protease_table if "SUMO" in row["Protease"])
    assert sumo_row["Recognition"] == "no linear motif"
    assert sumo_row["Scar, C-terminal tag"] == "not applicable"


def test_the_provenance_states_the_tables_incompleteness():
    """An export that showed the table without this would overstate it."""

    limitations = " ".join(record.limitations for record in PROVENANCE.evidence)
    assert "deliberately incomplete" in limitations
    assert "3xFLAG" in limitations
    assert PROVENANCE.references
