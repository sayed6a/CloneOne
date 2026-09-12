# CloneOne 1.3.0 — input, host and interface revision

This update extends the audited, delivered 1.3.0 scientific-expression source. The baseline source ZIP has SHA256 `db2964b1713e4f6c268f6e8daef607ff89d9cf1467b83eba679bbc71796d419e` and passed 480 tests. The version remains **1.3.0**. The GOI donor list is unchanged.

The audit and implementation prompt are included as `PRE_IMPLEMENTATION_AUDIT.md` and `INPUT_INTERFACE_EXPRESSION_PROMPT.md`. The scientific rationale, primary references and method limitations are in `EXPRESSION_SCIENTIFIC_RATIONALE.md`. The updated suite passes **512 tests**; the verification scope and environment are recorded in `validation/INPUT_HOST_INTERFACE_VALIDATION.md`.

## What changes

| Area | Result |
|---|---|
| DNA inputs | One metadata resolver and summary reused by the existing controls: gene/CDS name, organism, molecule type, length, GC and complete-CDS orientation evidence |
| Naming | FASTA header fields, GenBank annotations and selected CDS metadata are recognized. A display name and organism can be edited without changing the sequence or original accession |
| Orientation | ATG, GTG and TTG are screened at complete input boundaries on both strands; stop codons follow the stated NCBI code. Partial, ambiguous or competing results remain unresolved |
| GOI recipients | Prokaryotic/Eukaryotic selection precedes the host list. Bacterial strains, archaea, yeast, insect cells, mammalian lines, algae and fish contexts use a shared registry |
| Custom recipients | Exact aliases are resolved locally. An explicit taxonomy lookup can validate a scientific name. The resolved category, any surrogate codon preset and its limitations are shown |
| GOI checks | Actual CDS integrity, imported introns/split features, source-label conflicts, regulatory motifs, existing leaders and terminal fusion matches are checked before design |
| Protein analysis | Shared motif and hydropathy screens now agree across the main protein, GOI and targeting tools; exact sequence regions and recipient-specific actions remain visible |
| Model evidence | Existing imports are retained. HMMER 3 hmmscan/hmmsearch domain tables can now be imported with the original FASTA, version and database release |
| DNA handoff | Selected protein boundaries, evidence and recipient identity follow the designed CDS. Cutting an imported region raises a warning; incompatible recipient genetic codes are rejected |
| Navigation | Main-tab visits start at their entry page. Home guides return to their parent. Route changes and native tab clicks request a scroll to the top |
| Display | Responsive navigation, touch-sized controls, safe logo spacing, and explicit light/dark preferences |
| Language | English, German and Simplified Chinese interface preferences persist through tool resets and navigation within the session |
| Comments | The existing Support form accepts name/institution and threaded replies. The existing moderation service supports either Supabase or a private GitHub comments repository |

The previous RNA workflow, transcript import/isoform/genome features, Sanger indel handling, annotated translation, restriction and cloning fixes are retained. This revision does not create a second protein-analysis tool, DNA designer, uploader or comments system.

## Install the update

The patch is against the **delivered 480-test source**, not an arbitrary repository that also calls itself 1.3.0. If you have made additional local edits, use the check below and review any conflict before applying.

1. Stop the local CloneOne process. Open Terminal in the actual source folder containing `pyproject.toml`, `README.md` and the `cloneone/` directory. Being in its parent directory causes “No such file or directory” errors.
2. Inspect `git status --short` and keep a copy of any local work. Create a working branch when your current changes are accounted for:

   ```bash
   git switch -c feature/input-host-interface
   git apply --check "$HOME/Downloads/CloneOne_v1.3.0_Input_Host_Interface_Update.patch"
   git apply "$HOME/Downloads/CloneOne_v1.3.0_Input_Host_Interface_Update.patch"
   ```

3. Update the existing environment and run the tests:

   ```bash
   python -m pip install -e ".[dev]"
   python -m pytest -q
   cloneone --version
   cloneone
   ```

   Alternatively, use the committed lockfile:

   ```bash
   uv sync --extra dev --frozen
   uv run python -m pytest -q
   uv run cloneone
   ```

4. Review the changes locally, then use your normal GitHub/Streamlit deployment workflow. This package does not push or deploy anything.

The ZIP is a complete source tree under `CloneOne/`. It can be extracted into a new folder and installed with the same environment commands. Avoid merging it over an existing folder without reviewing local edits; obsolete files can remain when folders are simply overlaid.

Do not apply this patch a second time or force a failed check. `git apply --reverse --check` can help identify an already applied patch. The final patch also passes a dry run against a clean extraction of the recorded baseline.

## Using the revised inputs

A FASTA header may be written as:

```text
>record_1 [gene=fimH] [organism=Escherichia coli]
ATGAAAGCTGCTGCTTAA
```

This is a **synthetic parser example**, not the biological fimH sequence. Structured pasted metadata is also accepted:

```text
Gene: GAPDH
Organism: Homo sapiens
Sequence: ATGAAAGCTGCTGCTTAA
```

Whitespace is normalized; ambiguous bases are retained and reported, never silently removed to manufacture a complete CDS. Multiple FASTA records remain separate selectable records. The display identity can be changed in the existing name field or the shared **Gene / CDS name and organism** expander. Original annotations/accessions remain available as provenance. A multi-gene genome is not arbitrarily renamed after its first gene.

Orientation is a limited complete-input CDS screen. It does not determine genomic strand from an unannotated fragment with UTRs, identify the true start site or reverse-complement the input automatically. Full ORF/transcript analysis remains available in the existing tools. GC uses known A/C/G/T/U bases as its denominator; ambiguity is disclosed.

## Host evidence and codon optimization

The recipient selector is independent of the donor label. Selecting a yeast recipient for a bacterial source does not automatically add a secretion signal or rewrite a protein terminus. The software first reports actual sequence findings and then applies explicit construct choices.

The bundled preferred-codon maps are small heuristic presets. BL21/K-12, Sf9/High Five and HEK293/CHO share values within each pair. The UI states this; selecting a derivative does not imply that its tRNA pool or production phenotype has been measured. Unsupported hosts use **sequence constraints only**, unless a full documented codon-frequency table is supplied.

Custom-host validation resolves a specific identity and category. It uses the nearest represented taxonomic ancestor only when a single supported profile is available. An ambiguous match or no available profile does not silently become E. coli. A species match cannot validate a custom cell line's production phenotype. Only the organism name is sent during the explicit NCBI lookup; sequence data are not submitted.

Both GOI and protein-directed DNA design accept this JSON structure for frequencies:

```json
{
  "host": "EXACT SELECTED HOST NAME",
  "source": "Dataset or publication identifier, plus how the reference genes were selected",
  "release": "Dataset release or retrieval date",
  "genetic_code": 11,
  "frequencies": {"AAA": 0.0}
}
```

This abbreviated example is **not a valid frequency table**. Supply every sense codon for the selected genetic code, including explicit zero values. Values must be finite and nonnegative, and every amino acid must have at least one nonzero synonymous codon. The host name and genetic code must match the design. The source is recorded; it is not independently authenticated. Preferred-codon match is not calculated in frequency/constraints mode. Translation preservation and remaining sequence constraints are verified separately.

GOI preflight screens at most 60,000 nt (20,000 residues). Protein-directed DNA design remains bounded to 5,000 selected residues; large genomic inputs should first be resolved to a CDS. Existing local RNA folding remains optional and bounded to the selected window.

## Protein evidence and selected products

The main output gives short findings and actions for the selected recipient, exact motif/region sequences, localization candidates, physicochemical properties, host comparison, linked DNA findings and an explicit DNA-design interval.

Hydrophobic segments are candidates. The screen cannot establish membrane topology, exclude beta-barrels, measure soluble yield, infer a 3D fold or prove secretion. N-X-S/T, basic clusters, ER-retention and peroxisomal candidates require context. LPXTG-like candidates are interpreted with downstream hydrophobic/basic-tail context. A fusion tag can be considered without claiming it will rescue solubility. The default procedure does not remove motifs.

Native evidence formats supported in the existing panel include SignalP 6 summaries, InterProScan 5 TSV, HMMER 3 domain tables, Infernal default tables and tRNAscan-SE tables. Sequence-bound JSON remains available for other documented methods such as CDD, topology, disorder, solubility and structure evidence. This release **imports** these external results; it does not install their models or run an external prediction automatically. No trained-model result is invented when a model has not run.

For HMMER, select the actual program. hmmscan identifies the protein on the query side; hmmsearch identifies it on the target side. Upload the original model-input FASTA and record the program version/database release. Alignment residues, model coordinates and envelope coordinates remain distinct. Independent and conditional E-values are not interchangeable. The configurable independent-domain E-value threshold is a review threshold, not a Pfam gathering cutoff. A table without a matching protein does not establish a negative result.

Designed CDS exports retain source intervals, input identity, evidence and the resolved recipient. A fragment that cuts through an imported region is explicitly flagged. The source evidence remains evidence about the original protein; a changed construct may require new model runs. The chosen name appears in downstream analysis and the GOI FASTA/report package.

## Comments setup

Comments use the existing Support and private admin interfaces. New comments and public replies enter moderation; approved comments and team replies are shown publicly. Name/institution fields are display information, not authenticated identity. Hiding a parent hides its reply chain.

To store comments in Git, create an initialized **private repository dedicated to comments**, then configure these environment variables on the server:

```text
CLONEONE_COMMENTS_ENABLED=true
CLONEONE_COMMENTS_BACKEND=github
CLONEONE_COMMENTS_GITHUB_REPOSITORY=OWNER/COMMENTS_REPOSITORY
CLONEONE_COMMENTS_GITHUB_BRANCH=main
CLONEONE_COMMENTS_GITHUB_TOKEN=<server secret>
```

Use a fine-grained token restricted to that repository with Contents read/write permission. Keep it in the server's secret environment, never in source, a browser field, a sequence report or the repository itself. Configure the same storage settings on the separate admin deployment, alongside its existing administrator credentials and MFA. The adapter writes only `comments.json` in the configured repository, uses SHA-based updates and retries conflicts. The storage limit is 500 rows / 650 KB; larger deployments should use the database backend. Submission bodies are never included in commit messages.

The public app refuses a public comments repository because pending text would otherwise be exposed through Git history. Hiding/deleting from the displayed feed does not erase old Git commits; the submission consent explains persistence. Existing session rate limits remain in effect. No remote comments were posted while developing or testing this update.

For existing Supabase installations, apply the included `deployment/supabase_comments.sql` migration to add `institution` and `parent_id` and update the read/insert policies. Run the accompanying read-only permission checks. Anonymous users still cannot moderate, update or delete rows. The migration was reviewed and the Python service was tested; it was not executed against a live production database in this task.

## Interface language and browser scope

Choose the language in the compact upper-right dropdown. The preference lasts for the active session, including resets and route changes; a new session starts in English. Language changes rerun the application within the existing session. The Theme selector was removed in the GUI controls revision; appearance follows the surrounding Streamlit/system color scheme. Values used by scientific algorithms, sequences and user names remain canonical. No user sequence is sent to a translation service. See `GUI_CONTROLS_UPDATE.md` for this revision's validation and scope.

The distributed catalogues were generated offline with OPUS-MT, with curated core labels, key scientific warnings and terminology corrections. Long educational text is machine-assisted and has not received a complete professional bilingual review. Scientific exports retain their established English schemas. Uncatalogued text falls back to English. Model versions, source commits and notices are recorded in `UI_TRANSLATION_PROVENANCE.md`.

Chromium touch smoke checks and Streamlit UI tests are recorded in the validation evidence. The completed browser smoke check used a 390 × 844 touch viewport. A full desktop browser pass, Safari/WebKit and physical Chrome/Edge/Safari devices were not verified. A subsequent browser download after an environment reset was cancelled before network approval, so broader browser verification was not completed. The shared CSS uses responsive layout and standard touch targets; the automated UI tests also cover language persistence and navigation state.
