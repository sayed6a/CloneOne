# CloneOne v1.3.0 — RNA workflow update

Prepared 11 September 2026. Application version remains **1.3.0**.

This patch implements the attached RNA workflow prompt against the previously delivered **CloneOne_v1.3.0_Final_Construct_Validation_Update.zip** (the 551-test baseline). It does not assume that an independently edited Mac checkout has identical files.

Baseline ZIP SHA-256: `f6ca18b0f5f73566c077b35e854011d9fc1da6638f610d03aac87d3119ba4790`.
Local comparison commit: `465617cb370256f79af49c0c427ff959224ff36e` (an audit anchor, not a published GitHub commit).
The source ZIP supplied with this update contains this baseline plus the RNA patch.

## Inspection and root causes

- Source taxon appeared after sequence input and classification. A single biological-domain choice also restricted recipient hosts; separate RNA host dictionaries duplicated the catalogue already used by Protein Sequence Analysis.
- Restriction preparation accessed `PreparedInsertCheck.insert_counts`; the actual result field is `prepared_counts`. This could crash after successful preparation.
- Prepared cassette, digest and ligation were native tabs. The global tab-click handler scrolled every native tab to the top.
- RNA validation and final output were separate implementations. They used the original ligation result and offered repeated or inappropriate downloads.
- Streamlit removes widget values when a different page is rendered. Some Tools navigation also cleared the entire session. Returning could lose input settings or imported evidence.
- RNA extraction checked the alphabet of an entire genome before extracting the selected feature. The frozen archaeal reference exposed rejection caused by ambiguity outside an otherwise defined RNA region.

Already present and reused: explicit RNA strand/feature extraction, annotated RNA T-to-U import normalization, registered `rna_analysis` operation, shared restriction/Gibson/Golden Gate/homology engines, conservative annotation remapping, strict final DNA editing, current-sequence FASTA/GenBank export, and TIFF-derived map previews. The earlier RNA/CDS repair patch was inspected; unrelated CDS changes were not merged again.

## Implemented workflow

**RNA source taxon → RNA category/subtype → Gene / RNA sequence → Recipient host → Cassette preparation → Cloning Strategy → Prepared cassette → Digest where applicable → Ligation → Final Construct Validation.**

Source taxon controls the RNA vocabulary. Recipient prokaryotic/eukaryotic selection is independent and uses the same catalogue and custom-host validation as Protein Sequence Analysis. Legacy E. coli K-12/MG1655 and Pichia names resolve to their existing canonical hosts. Old unspecified “Other” hosts require a specific or validated custom selection; they are not silently assigned a bacterial species or mammalian cell line.

Cassette naming reuses the loaded or user-edited sequence name. Processing components and the terminator/boundary control remain. The stop-codon control explicitly states that it is not applicable to noncoding RNA. No automatic RNA mutation or protein codon optimization is introduced.

The vector is retained internally with its annotations. A multi-record vector upload is rejected with an instruction to supply one DNA vector. The RNA summary has no CDS orientation screen. One **Predicted promoter and terminator** section follows the vector input summary; it distinguishes imported annotations from RNA-class requirements and unverified activity.

Restriction mode and enzyme choices appear once. One table reports only the selected recognition sequences, positions, cut boundaries, counts and strategy compatibility. Preparation uses the chosen enzymes and existing primer/cloning services. Successful preparation reveals digestion; a successful digest reveals ligation. Gibson, Golden Gate and homology use their existing preparation products and show a digest only when the engine produces one.

Successful ligation automatically opens the distinct RNA **Final Construct Validation** stage. The same renderer is available under RNA in Tools and Cloning Workflow, and at `/rna-final-construct-validation`. **Back to RNA Expression Cloning** restores the preceding settings and intermediate products. RNA and CDS reviews keep separate sequence/editor state.

RNA final review reuses **Manual Annotation → Add Features → Final vector map and illustrate**. It shows the current selected RNA strand instead of applying a whole-vector CDS frame to noncoding RNA. DNA edits remap annotations conservatively; **Update RNA validation** refreshes RNA findings explicitly. The final checks include the current RNA location/orientation, intended-sequence comparison where known, current junctions, selected cloning sites, annotation status, promoter/terminator context and construct identity. Missing intent or unreliable mapping remains unverified.

Annotation names and qualifiers from selected GenBank RNA features follow their actual extracted and ligated coordinates. Source metadata is retained; long transcript sequences are represented by length and hash in GenBank provenance rather than duplicated into comments. An edit that destroys a location is flagged instead of inventing replacement coordinates.

## Exports

| Stage | Downloads |
| --- | --- |
| Prepared RNA cassette | FASTA of the generated preparation |
| Digest | FASTA for actual generated cassette/vector fragments |
| Ligation | Ligated FASTA; optional rough circular TIFF at 600 dpi |
| Final Construct Validation | Latest edited FASTA, annotated GenBank, circular or linear TIFF at 600 dpi |

The final page offers only the three final exports. Use **Back to RNA Expression Cloning** to download an intermediate ligation product. Rough output is explicitly an intermediate product; it is not regenerated from, or substituted for, final manual edits. No PNG, CSV or JSON download is exposed by the RNA workflow. An optional evidence template is displayed inline.

Displayed final maps are decoded from the downloadable TIFF, so labels, orientations and features use identical layout data. Edited sequence, topology, names, sites or annotation changes invalidate the applicable preview/export acknowledgement. Restriction-site selection highlights DNA without mutating it.

## Validation

- **572 tests passed** across the complete application suite. The baseline contained 551 tests; existing test modules were extended with 21 cases.
- The targeted RNA/state/public-route run passed **52 tests**; the final full run includes the latest stricter final-export assertions.
- **13 frozen NCBI records passed 721 checks**, covering 289 RNA features and 18 representative RNA type/strand cloning paths. Original accession/version and file SHA-256 are checked against `benchmarks/reference_panel.json`.
- The RNA paths compare extracted sequence with Biopython's INSDC feature extraction, check actual ligation coordinates and qualifiers, make a controlled edit, and verify matching FASTA/GenBank sequence and RNA extraction.
- Tests exercise single/double restriction, prepared-site validation, automatic and direct final entry, restored settings/evidence, explicit refresh, latest-sequence export, and reset invalidation. Circular and linear previews are pixel-identical to their TIFFs; RNA TIFF resolution is 600 dpi. Representative maps were also visually inspected.
- Test environment: Linux, Python 3.12.14, Streamlit 1.62.0 and Biopython 1.88. Exact package versions, source hashes, test output and reference results are under `docs/validation/rna_workflow_*`.

Run the complete tests in an installed CloneOne environment:

```bash
python -m pytest -q
```

Run the extended offline reference checks against the separately supplied, unchanged reference dataset:

```bash
python benchmarks/run_reference_benchmark.py --data /path/to/CloneOne_Reference_Test_Data/references --rna-cloning --output rna_reference_results.json
```

## Apply the patch

Use the actual repository root containing `pyproject.toml`, `cloneone/` and `tests/`. For the Mac path previously used in this project:

```bash
cd /Users/sayedabdullah/CloneOne_project/CloneOne
git status --short
git apply --check ~/Downloads/CloneOne_v1.3.0_RNA_Workflow_Update.patch
```

Save any work in progress before modifying the checkout. Only after the check succeeds, apply and test:

```bash
git apply ~/Downloads/CloneOne_v1.3.0_RNA_Workflow_Update.patch
python -m pytest -q
```

If the check reports mismatched files, the checkout differs from the stated baseline. Do not force the patch or replace individual scientific modules blindly. The updated source ZIP provides a complete, matched source tree for comparison or a separate checkout. This update does not install dependencies, push to GitHub or deploy the app.

## Remaining limits

- Browser pixel scrolling and touch behavior were not exercised in a live Chrome/Safari/Edge session. Streamlit AppTest covers the Python navigation/state behavior; the RNA-specific JavaScript exclusion was inspected. A live desktop/mobile check remains necessary.
- The host catalogue identifies recipients; it does not establish expression, maturation, modification, localization or RNP assembly. Cross-host, archaeal and organellar contexts remain explicitly unverified where specific evidence is absent. There is no newly bundled terrestrial-plant expression profile; existing algae and validated custom taxa remain available.
- The promoter/terminator section exposes existing annotations and requirements. It does not add a trained de novo promoter predictor. Optional Rfam/Infernal evidence still requires a sequence-bound external result; no database is bundled.
- The frozen panel is a sequence/annotation/transfer benchmark, not measured biological expression accuracy. Blind classification remained unresolved for the 289 RNA feature cases in this run; no trained family model was invoked.
- Existing restriction and Golden Gate circular-vector requirements remain. Ambiguity inside a selected RNA outside A/C/G/T/N must be resolved explicitly. GenBank may emit a non-sequence wrapping warning for a long original NCBI provenance URL; round-trip sequence and feature checks pass.
- Existing reviews are session-local. Their persisted controls survive stage navigation, not closing the server session. Ambiguous annotation remaps still require review.

The RNA vocabulary and evidence boundaries reuse the application's RNA services and are consistent with [Rfam's archaeal guide-RNA family entry](https://rfam.org/family/RF00095), [Rfam's genome-annotation workflow](https://docs.rfam.org/en/latest/genome-annotation.html), and the [NCBI prokaryotic RNA annotation process](https://www.ncbi.nlm.nih.gov/refseq/annotation_prok/process/). These resources support family/annotation methods, not predicted expression success in an arbitrary recipient.

## Changed files

| File | Change |
| --- | --- |
| `benchmarks/run_reference_benchmark.py` | Optional offline RNA cloning/export contracts, using the existing pinned reference panel. |
| `cloneone/data/public_tools.json` | RNA final-validation public route and updated workflow descriptions. |
| `cloneone/public_tools.py` | Allowlisted shared RNA final-review renderer. |
| `cloneone/services/construct_validation.py` | Current-DNA RNA preservation, linear transcription order, annotation/junction/site review. |
| `cloneone/services/expression_hosts.py` | Preserve legacy RNA hosts and aliases in the existing central recipient catalogue. |
| `cloneone/services/rna_analysis.py` | RNA source-taxon category/subtype choices, reusing the existing classification vocabulary. |
| `cloneone/services/rna_expression.py` | Independent shared recipient resolution, RNA annotation projection, source provenance, feature-first extraction. |
| `cloneone/ui/direct_tool_page.py` | State-preserving transitions between the registered RNA routes. |
| `cloneone/ui/evidence_controls.py` | Optional retention of RNA evidence uploads across stages and inline-only evidence templates. |
| `cloneone/ui/final_construct_validation.py` | RNA mode in the existing editor/features/map/export renderer; separate RNA/CDS review state. |
| `cloneone/ui/host_selection.py` | RNA wording in the existing recipient selector; default protein/GOI behavior preserved. |
| `cloneone/ui/navigation_state.py` | Exclude RNA review tabs from the global tab-click scroll-to-top handler. |
| `cloneone/ui/rna_tools.py` | Taxon-first input, simplified cassette preparation, continuous cloning stages and unified final review. |
| `cloneone/ui/sequence_input.py` | Optional RNA-specific input summary without a CDS orientation screen. |
| `cloneone/ui/showcase.py` | Tools entry for RNA Final Construct Validation without clearing its workflow. |
| `cloneone/ui/workbench.py` | RNA final stage in workflow navigation, plus isolated shared review context. |
| `final_review_tools.py` | Do not infer a CDS/GOI annotation for an RNA review. |
| `tests/test_expression_workflow_state.py` | Extend RNA UI/state/export/navigation regression cases. |
| `tests/test_rna_tools_v110.py` | Extend taxon, host, extraction, metadata, sequence and review service cases. |
| `tests/test_web_discoverability_v2180.py` | Update the exact registry to 15 routes and test direct RNA final entry. |

Added documentation/evidence: `docs/RNA_WORKFLOW_UPDATE_PROMPT.md`, `docs/RNA_WORKFLOW_UPDATE.md`, and `docs/validation/rna_workflow_*`. No version or dependency file was changed.
