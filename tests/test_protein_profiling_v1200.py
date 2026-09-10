from cloneone.services.protein_profiling import (
    HOSTS,
    ORIGINS,
    external_tool_catalog,
    profile_protein_expression,
)


def test_prokaryotic_signal_and_tm_screen_is_conservative():
    seq = "MKKRRLLLLAVAVAAAGC" + "G" * 30 + "LLLLVVVVIIILLLVVV" + "G" * 40
    result = profile_protein_expression(seq, domain="prokaryotic", origin="Bacterial", host="E. coli cytoplasm")
    assert result["features"]["signal_peptide_candidate"] is not None
    assert result["features"]["tm_candidates"]
    assert "not a probability" in result["interpretation"].lower()


def test_eukaryotic_terminal_and_glycosylation_context():
    seq = "M" + "A" * 10 + "NVT" + "A" * 30 + "SKL"
    result = profile_protein_expression(seq, domain="eukaryotic", origin="Mammalian", host="HEK293/HEK293T")
    assert result["features"]["n_glycosylation_sequons"]
    assert any("PTS1" in hit["name"] for hit in result["features"]["terminal_motifs"])


def test_phage_profile_exposes_phrogs_and_hhpred_without_bundled_hit_claims():
    tools = external_tool_catalog("prokaryotic", "Bacteriophage")
    names = {row["tool"] for row in tools}
    assert "PHROGs" in names
    assert "HHpred" in names
    assert all("Optional" in row["integration"] or "Advanced optional" in row["integration"] for row in tools)


def test_domain_specific_origins_and_hosts_are_separate():
    assert "Bacteriophage" in ORIGINS["prokaryotic"]
    assert "Mammalian" in ORIGINS["eukaryotic"]
    assert "E. coli cytoplasm" in HOSTS["prokaryotic"]
    assert "CHO" in HOSTS["eukaryotic"]
