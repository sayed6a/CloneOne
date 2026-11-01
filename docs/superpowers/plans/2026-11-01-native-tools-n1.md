# Slice N1: the native tool framework and ORF Finder

Spec: `docs/superpowers/specs/2026-11-01-native-tool-screens-design.md` (approved 1 November 2026).
Branch: `feature/native-tools`, from `develop` = `main` = `63c1428`.
Ends with: a rebuilt, installed app where ORF Finder opens natively and instantly; every other tool
still opens through the engine, unchanged.

## Tasks

**1. Move ORF export helpers out of the UI module.**
`candidate_csv`, `candidate_dna_fasta`, `candidate_protein_fasta`, `all_six_frame_protein_fasta` and
`six_frame_translation_rows` move from `cloneone/ui/orf_common.py` into a new
`cloneone/services/orf_exports.py`. `orf_common` imports them from there, so the web pages are unchanged.
Tests: the web suite for ORF Finder and Translate passes untouched; a new test imports each helper from
its new home.

**2. Shared widgets** (`cloneone/desktop/tools/widgets.py`), with no tool knowledge:
`FormGroup` (numbered, bordered settings box), `ResultTable` (sortable, from rows of dicts, keeps the web
column order), `SequenceBox` (monospace, selectable, Copy), `MetricRow`, `NoticeBar` (info/warning/error in
CloneOne's colours), `RunBar` (primary Run button that becomes Cancel, with progress).
Tests: each widget on its own, including that `ResultTable` shows exactly the rows and columns it is given
and that `SequenceBox` text can be selected and copied.

**3. `ToolScreen` base** (`cloneone/desktop/tools/screen.py`): header (name, description, Reset), the input
row (current library item, "Choose another…"), a settings area, the run bar, a results area, the save row and
the collapsible method section. Subclasses fill `build_settings()`, `read_settings()`, `run(document,
settings)` and `show_results(result)`. Signals: `resultProduced(bytes, file_name, mime, input_ids)` for Save,
and `handoffRequested(route, payload)`.
Tests: a stub screen runs, shows results, reports an error in the notice bar, and the window stays responsive
while the worker runs.

**4. Library input** (`cloneone/desktop/tools/item_picker.py`): the item a tool was opened with, and a dialog
listing readable library items of the right kinds, reusing `LibraryStore`/`read_item` and the same size limit
as the web picker.
Tests: the picker lists only readable items of the given extensions; choosing one loads it; an item over the
limit is refused with the web's wording.

**5. ORF Finder screen** (`cloneone/desktop/tools/orf_finder.py`): settings (sequence type, NCBI genetic code,
start codons, minimum protein length, include partial ORFs), Run calling `analyze_orfs`, the candidate table
with the web's columns, the selected-candidate details, the ORF DNA box, "Send selected ORF to Translate"
(disabled unless the ORF is complete), the two exports and the method/references section. The RNA guardrail
warning and the classification caption are carried over word for word.
Tests: settings map to `OrfSettings`; running on a known sequence gives the expected candidates; the RNA
guardrail appears for an RNA-like input; a complete ORF enables the hand-off and a partial one does not.

**6. Parity with the web page.** One test drives the native screen and the Streamlit page (`AppTest`) with the
same library item and settings and compares: the candidate rows, the CSV bytes and the FASTA bytes.

**7. Route ORF Finder to the native screen.** `ToolPane` shows a native screen when one exists for the route
and the web view otherwise; the engine is not started for a native tool. Saving from a native screen goes
through the existing pending-result file and Save sheet, so links, history and crash-safety are unchanged.
Tests: opening ORF Finder creates no web view and starts no engine; opening a not-yet-converted tool still
uses the web view; saving a result from the native screen reaches the library with its link.

**8. Check in the real app, rebuild, install.** Open ORF Finder from the toolbar on a real library item,
run it, save the CSV, confirm the item appears with its link; measure how long the screen takes to open.
Then rebuild, reinstall, and report to the owner.

## Review focus

1. The native screen and the web page must agree on rows and exported bytes, for the same input.
2. No calculation is reimplemented: every number comes from `cloneone.services.orf_analysis`.
3. The window must stay responsive while a run is working, and a failed run must say why in plain words.
4. The web app must be untouched: its tests pass without modification.
5. Saving must produce the same library item, links and history as saving from the web screen does.
