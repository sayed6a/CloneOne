"""Which tools already have a native screen.

A route listed here opens as a Mac screen and needs no engine; every other
route still opens its Streamlit page in the web view, until its slice.
"""

from __future__ import annotations

from cloneone.desktop.tools.cds_expression import CdsExpressionScreen
from cloneone.desktop.tools.complement_reverse import ComplementReverseScreen
from cloneone.desktop.tools.construct_annotation import ConstructAnnotationScreen
from cloneone.desktop.tools.crispr_guide_finder import CrisprGuideFinderScreen
from cloneone.desktop.tools.design_primers import DesignPrimersScreen
from cloneone.desktop.tools.eukaryotic_cassette import EukaryoticCassetteScreen
from cloneone.desktop.tools.eukaryotic_sequence import EukaryoticSequenceScreen
from cloneone.desktop.tools.gc_calculator import GcCalculatorScreen
from cloneone.desktop.tools.goi_optimization import GoiOptimizationScreen
from cloneone.desktop.tools.guides import (
    CloningStrategyGuideScreen,
    CrisprSystemGuideScreen,
    GenomeIntegrationGuideScreen,
)
from cloneone.desktop.tools.lambda_red import LambdaRedScreen
from cloneone.desktop.tools.orf_finder import OrfFinderScreen
from cloneone.desktop.tools.plasmid_design import PlasmidDesignScreen
from cloneone.desktop.tools.plasmid_map import PlasmidMapScreen
from cloneone.desktop.tools.prokaryotic_expression import ProkaryoticExpressionScreen
from cloneone.desktop.tools.protein_analysis import ProteinAnalysisScreen
from cloneone.desktop.tools.protein_targeting import ProteinTargetingScreen
from cloneone.desktop.tools.restriction_sites import RestrictionSitesScreen
from cloneone.desktop.tools.rna_analysis import RnaAnalysisScreen
from cloneone.desktop.tools.rna_expression import RnaExpressionScreen
from cloneone.desktop.tools.rna_optimization import RnaOptimizationScreen
from cloneone.desktop.tools.screen import ToolScreen
from cloneone.desktop.tools.sequence_alignment import SequenceAlignmentScreen
from cloneone.desktop.tools.sequenced_validation import SequencedValidationScreen
from cloneone.desktop.tools.translate import TranslateScreen

NATIVE_SCREENS: dict[str, type[ToolScreen]] = {
    OrfFinderScreen.route: OrfFinderScreen,
    TranslateScreen.route: TranslateScreen,
    ComplementReverseScreen.route: ComplementReverseScreen,
    ProteinAnalysisScreen.route: ProteinAnalysisScreen,
    RestrictionSitesScreen.route: RestrictionSitesScreen,
    PlasmidMapScreen.route: PlasmidMapScreen,
    DesignPrimersScreen.route: DesignPrimersScreen,
    CrisprGuideFinderScreen.route: CrisprGuideFinderScreen,
    EukaryoticSequenceScreen.route: EukaryoticSequenceScreen,
    ProteinTargetingScreen.route: ProteinTargetingScreen,
    EukaryoticCassetteScreen.route: EukaryoticCassetteScreen,
    CloningStrategyGuideScreen.route: CloningStrategyGuideScreen,
    GenomeIntegrationGuideScreen.route: GenomeIntegrationGuideScreen,
    CrisprSystemGuideScreen.route: CrisprSystemGuideScreen,
    PlasmidDesignScreen.route: PlasmidDesignScreen,
    RnaExpressionScreen.route: RnaExpressionScreen,
    RnaOptimizationScreen.route: RnaOptimizationScreen,
    CdsExpressionScreen.route: CdsExpressionScreen,
    SequencedValidationScreen.route: SequencedValidationScreen,
    GoiOptimizationScreen.route: GoiOptimizationScreen,
    ConstructAnnotationScreen.route: ConstructAnnotationScreen,
    GcCalculatorScreen.route: GcCalculatorScreen,
    SequenceAlignmentScreen.route: SequenceAlignmentScreen,
    RnaAnalysisScreen.route: RnaAnalysisScreen,
    ProkaryoticExpressionScreen.route: ProkaryoticExpressionScreen,
    LambdaRedScreen.route: LambdaRedScreen,
}


def native_screen_for(route: str) -> type[ToolScreen] | None:
    return NATIVE_SCREENS.get(str(route))


def native_routes() -> tuple[str, ...]:
    return tuple(NATIVE_SCREENS)
