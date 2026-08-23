from io import BytesIO
from zipfile import ZipFile

import pytest

from expression_architecture import design_expression_construct, resolve_component
from expression_report import build_expression_package
from expression_tools import PREFERRED, optimize_cds, expression_assessment, buffer_guidance
from expression_visualization import final_construct_html, full_design_change_table_rows


def test_explicit_atg_start_codon_is_applied_and_logged():
    pref=PREFERRED["E. coli BL21(DE3)"]
    design=design_expression_construct(
        "GTGGAACTGTAA",
        "Bacterium",
        "E. coli BL21(DE3)",
        pref,
        start_codon_action="Use ATG",
        native_stop_action="Keep native stop",
        final_stop_codon="TAA",
    )
    assert design.preoptimization_cds.startswith("ATG")
    start_changes=[c for c in design.design_changes if c["category"]=="start_codon"]
    assert len(start_changes)==1
    assert start_changes[0]["original"]=="GTG"
    assert start_changes[0]["final"]=="ATG"


def test_c_terminal_tag_requires_native_stop_removal():
    pref=PREFERRED["E. coli BL21(DE3)"]
    his=resolve_component("His6","C",pref)
    with pytest.raises(ValueError,match="C-terminal tag/component"):
        design_expression_construct(
            "ATGGAACTGTAA",
            "Bacterium",
            "E. coli BL21(DE3)",
            pref,
            c_components=[his],
            native_stop_action="Keep native stop",
        )


def test_c_terminal_tag_after_stop_removal_is_in_frame_and_colored():
    pref=PREFERRED["E. coli BL21(DE3)"]
    his=resolve_component("His6","C",pref)
    design=design_expression_construct(
        "ATGGAACTGTAA",
        "Bacterium",
        "E. coli BL21(DE3)",
        pref,
        c_components=[his],
        native_stop_action="Remove native stop",
        final_stop_codon="TAA",
    )
    assert design.preoptimization_cds.endswith(his.dna_seq+"TAA")
    assert any(c["category"]=="c_terminal_tag" for c in design.design_changes)
    html=final_construct_html(design.preoptimization_cds,design.design_changes,[])
    assert "C-terminal component" in html


def test_expression_zip_has_uniform_outputs():
    pref=PREFERRED["E. coli BL21(DE3)"]
    original="GTGGAACTGTAA"
    design=design_expression_construct(
        original,"Bacterium","E. coli BL21(DE3)",pref,
        start_codon_action="Use ATG",final_stop_codon="TAA",
    )
    opt=optimize_cds(design.preoptimization_cds,"E. coli BL21(DE3)",avoid_sites=[])
    assessment=expression_assessment(opt.protein,"E. coli BL21(DE3)")
    buffers=buffer_guidance(assessment["properties"],assessment["tm_regions"])
    rows=full_design_change_table_rows(design.design_changes,opt.changes)
    payload=build_expression_package(
        "test",original,"E. coli BL21(DE3)",design,opt,assessment,buffers,rows
    )
    with ZipFile(BytesIO(payload)) as z:
        names=set(z.namelist())
        assert "CloneOne_expression_DNA.fasta" in names
        assert "CloneOne_expression_protein.fasta" in names
        assert "CloneOne_expression_report.pdf" in names
        assert "CloneOne_modification_log.csv" in names
        assert "CloneOne_expression_summary.json" in names
        assert z.read("CloneOne_expression_report.pdf").startswith(b"%PDF")
