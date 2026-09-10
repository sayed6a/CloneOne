from cloneone.services.expression import ExpressionDesignRequest, run_expression_design


def test_expression_service_roundtrip():
    req=ExpressionDesignRequest(
        target_cds="ATGGAACTGGCTGCTGCTGCTGCTGCTTAA",
        donor_group="Bacterium",
        expression_host="E. coli BL21(DE3)",
        host_profile="E. coli BL21(DE3)",
        codon_strategy="Balanced optimization",
        n_components=[], c_components=[],
        avoid_sites=["EcoRI"],
    )
    out=run_expression_design(req)
    assert out.optimization.protein_unchanged
    assert out.design.preoptimization_cds


def test_no_codon_changes_reports_sites_on_the_actual_unchanged_dna():
    req=ExpressionDesignRequest(target_cds='ATGGAATTCTAA',donor_group='Bacterium',
        expression_host='E. coli BL21(DE3)',host_profile='E. coli BL21(DE3)',
        codon_strategy='No codon changes',avoid_sites=['EcoRI'])
    out=run_expression_design(req).optimization
    assert out.optimized=='ATGGAATTCTAA' and out.changed_codons==0
    assert not out.removed_sites
    assert any(row[0]=='EcoRI' for row in out.remaining_sites)
    assert any('No codon changes' in message for message in out.warnings)
