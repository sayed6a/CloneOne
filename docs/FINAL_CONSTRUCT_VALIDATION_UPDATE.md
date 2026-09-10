# CloneOne v1.3.0 — Final Construct Validation update

Prepared 10 September 2026. Application version remains **1.3.0**.

The focused patch implements **Manual Annotation → Add Features → Final vector map and illustrate**. The complete regression suite passed **551 tests in 36.88 seconds**. Four additional frozen GenBank records passed sequence, coordinate and qualifier transfer checks.

## Audited baseline and existing fixes

This update is based on `CloneOne_v1.3.0_Input_Host_Interface_Update.zip` (the delivered 512-test source), SHA-256 `a997aa110ebaa346f2936207e5d51a04aa348c59e6c004cc32637e968ed0f5b9`, plus these existing project patches, in order:

1. `CloneOne_v1.3.0_Plasmid_MCS_Illustration_Fix.patch`
2. `CloneOne_v1.3.0_Circular_Map_Centerline_Fix.patch`

Both existing fixes were inspected and incorporated into the baseline before making this patch. The local audit baseline commit is `39c71948cc39e9eb1086b8be2b886d1f407e8b21`; this is an audit identifier, not a commit assumed to exist on your Mac.

| Existing project work | Audit decision |
|---|---|
| MCS restriction labels, collision-aware map layouts and raster export | Preserved and reused. |
| Circular feature strokes aligned with arrows and label centres | Preserved; those changes are not repeated in this patch. |
| Existing six-frame translation, CDS qualifier interpretation, feature extraction and cloning finalization | Extended through their current interfaces. |
| Full editable construct with explicit translation refresh and conservative annotation remapping | Missing in the audited implementation; added. |
| Final display decoded from the exact exported TIFF, for both map topologies | Added. Long tangent labels also needed additional clearance checks. |
| `CloneOne_v1.3.0_Paste_Input_FASTA_Export_Revision.patch` | Inspected but not merged wholesale: its `expression_report.py` hunk conflicts with the retained-name update. Final-review FASTA output is handled directly and has a biological header without application branding. |

This archive is a reproducible update to the baseline above. It does not establish the state of your local branch or incorporate unrelated later patches from other tasks.

## Apply the patch

Use the actual CloneOne directory containing **both** `pyproject.toml` and `cloneone/ui/workbench.py`. Keep a commit or backup of your current work. The two existing map patches above must already be present; do not reapply them if installed.

```bash
pwd
ls pyproject.toml cloneone/ui/workbench.py
git status --short
source .venv/bin/activate
git switch -c fix/final-construct-validation
git apply --check ~/Downloads/CloneOne_v1.3.0_Final_Construct_Validation.patch
```

If the check succeeds:

```bash
git apply ~/Downloads/CloneOne_v1.3.0_Final_Construct_Validation.patch
python -m pytest -q
```

No new runtime dependency is introduced. Restart the local application after applying the patch. If you do not have a development environment, install the project's declared development dependencies with `python -m pip install -e '.[dev]'` in your virtual environment.

If the forward check fails, this read-only check can identify an already-applied patch:

```bash
git apply --reverse --check ~/Downloads/CloneOne_v1.3.0_Final_Construct_Validation.patch
```

If both checks fail, the local files differ from the audited baseline. Compare those files before merging; do not force the patch or silently exclude failing hunks. The supplied full source ZIP can be opened in a separate folder for comparison. It should not be extracted over a branch containing newer changes.

## Implemented behavior

### Manual Annotation

The complete ligated construct loads automatically through the existing handoff. Uploaded constructs use the same editor. There is no entry-stage topology selector; the input or workflow topology is retained internally.

The wrapped DNA editor accepts insertions, deletions and substitutions. Leaving the field or using Ctrl/Cmd+Enter commits the edit. The length, annotation coordinates and working construct update together. The adjacent read-only translation is hidden as stale until **Update Translation** is clicked. All six frames are available, with +1 initially selected. The genetic code can be selected explicitly; imported CDS translation tables remain authoritative for their own CDS checks.

Restriction selection uses the existing recognition/cut service. It highlights a native textarea selection and a numbered DNA context, reports recognition coordinates and both strand cut boundaries, and does not edit DNA. Origin-spanning recognition sequences have an additional start-of-record context.

GOI checks show coding start/end, strand, first coding frame, selected-frame agreement, sequence-length phase, valid start/terminal stop, internal stops, protein comparison and junction codons. CDS translation uses existing `codon_start`, `transl_table`, joined-part and supported `transl_except` handling. A whole-vector frame mismatch is separate from a damaged CDS.

### Add Features

Existing annotations and qualifiers are retained. Only the selected GOI name is editable in its table; type, coordinates, strand, frame and qualifiers are read-only. Missing features can still be entered explicitly using the existing feature representation.

Edits shift unaffected downstream coordinates. Internal edits retain mappable features but mark their biological interpretation for review. Deleted boundaries, unsupported locations and indels with ambiguous placements across repeat boundaries are quarantined with their original metadata and no guessed current coordinates. Whole-record source annotations retain the full current extent. Undo retains five committed DNA states; reset restores the loaded construct.

Selected GenBank CDS features are projected through their actual extraction coordinates and then located in the final assembly. Source-file coordinates are never copied directly into the vector. Custom GOI display names, source identity and relevant qualifiers are retained. Missing or ambiguous placement is reported. A ligation interval without CDS evidence is identified as a GOI region with unverified coding identity.

### Final vector map and illustrate

Circular and linear maps use the current committed DNA and mapped annotations. The displayed image is decoded from the same TIFF offered for download, including the branding footer. Long names that cannot fit safely within a circular feature band use external horizontal labels. Titles wrap, and linear labels have additional side and vertical space. Supported restriction cut labels use cut-boundary coordinates.

The final output section offers exactly **FASTA, GenBank and TIFF**. Both map topologies support lossless TIFF at 300 or 600 dpi. PNG is used only as an internal display encoding. Stale translation or invalid DNA prevents final downloads; a map must be generated before TIFF becomes available. Review acknowledgement is tied to the current result and settings.

FASTA and GenBank contain the current edited sequence. GenBank exports retain mapped annotations and document unmapped annotations in the comment without assigning false feature coordinates. Valid changed CDS translations are recalculated; original translations/protein identifiers are retained as source qualifiers rather than asserted as identities of the edited protein.

## Implementation files

| File | Change |
|---|---|
| `cloneone/ui/final_construct_validation.py` | Three-stage review interface, editor state, explicit translation refresh, GOI naming, current-result exports. |
| `cloneone/ui/workbench.py` | Existing workflow handoff and upload integration; removes superseded review UI/callbacks. |
| `final_review_tools.py` | Working sequence, bounded edit differences, review identity, GOI checks, metadata projection and final sequence exports. |
| `feature_tools.py` | Review-mode coordinate remapping; other callers retain their existing behavior. |
| `cloneone/services/feature_coordinates.py` | Coordinate-aware translation-exception transfer. |
| `cloneone/services/plasmid_mapping.py` | Retains supported fuzzy location endpoints in GenBank export. |
| `visualization.py` | Shared TIFF/preview result, label clearance, wrapped titles and sequence/translation highlighting. |
| `scripts/validate_final_construct_references.py` | Offline, reproducible checks against the external frozen reference ZIP. |
| `tests/test_final_construct_revision.py`, `tests/test_final_construct_ui_revision.py` | Known-answer sequence, metadata, export and Streamlit interaction regressions. |
| `tests/test_annotation_input_ui_v2132.py`, `tests/test_final_review_v29.py`, `tests/test_final_review_v292.py`, `tests/test_final_review_v293.py`, `tests/test_frontend_v210.py`, `tests/test_frontend_v2101.py`, `tests/test_ui_metadata_v2126.py` | Updates assertions for the requested replacement interface and explicit missing-CDS evidence. |
| `docs/FINAL_CONSTRUCT_VALIDATION_UPDATE.md`, `docs/validation/final_construct_*` | Scope, baseline, methods, environment and validation evidence. |

## Methods and validation evidence

The patch reuses Biopython extraction and translation and CloneOne's shared coordinate representation. INSDC qualifiers and compound locations have defined biological meaning; they cannot be replaced by a length-only frame check. [INSDC feature table](https://www.insdc.org/submitting-standards/feature-table/), [Biopython SeqFeature documentation](https://biopython.org/docs/latest/api/Bio.SeqFeature.html).

For text edits, the existing interval remapper was extended with a conservative review mode. A bounded `SequenceMatcher` handles small changed regions; changed-middle products above 1,000,000 are treated as replacements. This fills the editor coordinate-transfer gap without adding a genome aligner or claiming a biologically unique alignment. Repeat-boundary ambiguity is explicitly retained.

For maps, retaining the existing Pillow renderer avoids an additional SVG conversion dependency and the previous two-layout disagreement. The exported TIFF is lossless LZW with DPI metadata; the displayed preview is decoded from its pixels. [Pillow TIFF documentation](https://pillow.readthedocs.io/en/stable/handbook/image-file-formats.html#tiff).

Test environment: Python 3.12.14, Biopython 1.88, Streamlit 1.62.0, Pillow 12.3.0, pytest 9.1.1, pandas 3.0.5, NumPy 2.5.3, Linux x86-64. Existing dependency declarations and lockfile are unchanged. Exact environment and test output are included under `docs/validation/`.

The 551-test suite covers the requested sequence edits, six frames, explicit refresh, restriction highlighting without mutation, coordinate shifts, uncertain mappings, custom names, metadata handoff, fresh exports and circular/linear TIFF pixel identity. Streamlit AppTest exercises the real review panel and direct-input workbench. Representative 600 dpi circular and linear images with long labels were visually inspected.

The frozen-reference check reads the project's 8 September 2026 NCBI snapshot, verifies each input SHA-256, extracts the selected CDS, assembles it, shifts it by an upstream insertion, exports it and compares sequence and qualifiers. All four cases passed:

| Accession | Case |
|---|---|
| [AH002844.2](https://www.ncbi.nlm.nih.gov/nuccore/AH002844.2) | INS genomic joined CDS projected to cloned coding sequence. |
| [NM_002046.7](https://www.ncbi.nlm.nih.gov/nuccore/NM_002046.7) | GAPDH transcript CDS. |
| [NM_001101.5](https://www.ncbi.nlm.nih.gov/nuccore/NM_001101.5) | ACTB transcript CDS. |
| [NC_012920.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1) | Mitochondrial COX1, translation table 2. |

These compare transfer consistency against the same source annotations; they are not independent biological or expression-accuracy benchmarks. Reference sequences are not bundled in the application. To reproduce with the separately supplied reference archive:

```bash
python scripts/validate_final_construct_references.py \
  ~/Downloads/CloneOne_Reference_Test_Data.zip final_construct_reference_results.json
```

## Remaining limitations

- The final editor retains its strict A/T/G/C input policy. Whitespace is accepted; ambiguity symbols require resolution before loading or committing.
- Large replacements, repetitive boundary edits, remote/mixed-strand locations and unsupported recoding exceptions may require manual annotation review. A map or computational PASS does not prove the intended protein or experimental function.
- Joined CDS translations follow their annotated parts. The displayed frame describes the first coding base; a single whole-record frame may not span all exons, and joined-CDS junction context is not presented as a single continuous genomic junction.
- Automated Streamlit interaction and image checks passed. Native browser text-selection behavior and mobile rendering still require checks in actual Chrome, Safari and Edge; no cross-browser result is claimed. Existing Streamlit HTML-component deprecation notices remain.
- Dense whole-genome maps and arbitrarily large labels have not been load-benchmarked. The reviewed scope is interactive CDS/plasmid constructs.

No sequence is automatically frame-corrected, and no experimental validation is inferred from these software checks.
