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
