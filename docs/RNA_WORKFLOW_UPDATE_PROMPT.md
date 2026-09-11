CloneOne v1.3.0 — RNA Expression Cloning Workflow Redesign and Final Construct Validation

You are updating the existing CloneOne v1.3.0 codebase.

Scope:
Tools → Cloning Workflow → RNA Expression Cloning Tool

Before making changes, inspect the current implementation of the RNA Expression workflow, shared sequence-input functions, RNA classification, expression-host selection, restriction-cloning logic, cassette construction, digestion/ligation workflow, final validation, navigation, and export utilities.

Reuse existing functionality wherever possible. Do not duplicate sequence parsers, cloning logic, expression-host databases, restriction-site logic, annotation models, or export functions. Do not redesign unrelated tools and do not reset or change the current CloneOne v1.3.0 version.

The goal is to make RNA Expression Cloning behave as one continuous RNA-specific cloning workflow rather than a collection of disconnected panels.

The intended overall flow is:

RNA source taxon
→ RNA category/type
→ Gene / RNA sequence
→ Expression host / cell system
→ RNA expression cassette preparation
→ Cloning Strategy
→ Prepared RNA cassette
→ Digest
→ Ligation and clone
→ Final Construct Validation

1. RNA SOURCE TAXON MUST BECOME THE PRIMARY SELECTION

At the top of the RNA Expression Cloning workflow, make:

"RNA source taxon"

the first and primary biological selection.

The taxon selection should determine which relevant downstream RNA categories are presented.

The UI should follow the logic:

RNA source taxon
→ RNA category
→ RNA subtype or specific RNA class where applicable

Examples may include bacterial, archaeal, eukaryotic, viral, synthetic, or other currently supported taxonomic/context categories.

Do not force protein-centric categories onto RNA workflows.

The purpose is that RNA type choices should be biologically meaningful for the selected source taxon.

Reuse the existing RNA classification and context logic where possible rather than creating a second classification system.

2. EXPRESSION HOST / CELL SYSTEM

The current:

"Expression host / cell system"

selection is too restricted and mainly exposes E. coli or bacterial systems.

Expand this selection by reusing the popular expression hosts / cell systems already supported by:

Tools → Protein Sequence Analysis

Where biologically appropriate, expose the same major host-system categories in the RNA Expression Cloning workflow.

This may include supported systems such as:

- E. coli
- Other bacterial hosts
- Yeast
- Pichia / Komagataella where supported
- Insect-cell systems
- Mammalian-cell systems
- Plant systems
- Other expression systems already present in CloneOne

Do not create an independent duplicate host database.

The RNA workflow should call or reuse the same shared host/cell-system definitions used elsewhere in CloneOne.

Host selection should still remain context-aware. Do not imply that every RNA type can be functionally expressed in every host system.

3. RNA EXPRESSION CASSETTE PREPARATION

Simplify the current section named:

"RNA expression cassette preparation"

Remove the current promoter/terminator table from this section.

Also remove instructional or explanatory text such as:

"Resolve the RNA insert and only the RNA-specific context that must travel with the construct."

"T7-directed or host-RNAP RNA transcript production · Compatible for transcript-production objectives"

"Transcription of rRNA does not by itself demonstrate mature, modified or ribosome-incorporated rRNA."

"Do not codon-optimize rRNA."

These messages should not occupy the main cassette-preparation interface.

Keep scientific warnings only where they are directly required for validation or user safety, and present them contextually rather than as permanent blocks of text.

In this section, retain only controls that directly prepare the RNA cassette.

The user should see:

- Terminator option
- Stop-codon option where biologically relevant

Do not show promoter selection here because promoter prediction/information will be presented later in the workflow.

Remove:

"RNA cassette name"

The cassette should reuse the sequence name already established after loading the sequence under:

"Gene / CDS sequence"

If the uploaded FASTA or GenBank file contains a valid sequence name, use that name.

If the user manually entered a name there, preserve and reuse it throughout the workflow.

Do not make the user name the same construct twice.

4. CLONING STRATEGY SECTION

In section:

"4. Cloning Strategy"

remove "Vector record" from the visible GUI.

The vector record may remain internally available where required by the cloning logic, annotation pipeline, or export functions, but it should not appear as a visible user control or table unless a later workflow specifically requires it.

Also remove the visible:

"CDS orientation evidence"

tab/section and its associated information from this RNA cloning workflow.

The RNA workflow should instead use RNA insert orientation and GOI/RNA-region information where required.

Do not expose protein/CDS-specific orientation evidence that is not useful for the RNA insert.

5. INPUT SUMMARY AND PROMOTER / TERMINATOR PREDICTION

After the existing Input Summary, create a new heading:

"Predicted promoter and terminator"

Move the existing promoter and terminator information/table to this location.

The table should contain the promoter and terminator predictions currently available in the RNA workflow.

Do not duplicate the same promoter/terminator table elsewhere.

The intended order should be:

Input Summary

Predicted promoter and terminator

Cloning method / Cloning Strategy

6. RESTRICTION CLONING UI

When the user selects:

Cloning method → Restriction Cloning

simplify and reorder the interface.

The first option should be:

"Restriction-cloning mode"

with choices corresponding to:

- Double restriction
- Single restriction

Use the terminology already established in CloneOne if slightly different labels currently exist.

After the mode selection, show:

Restriction site selection

Then show one concise verification table containing only the restriction sites selected for this cloning strategy.

The verification table should allow the user to confirm:

- Selected enzyme/site
- Recognition sequence
- Relevant cut position
- Whether the site is compatible with the selected cloning mode
- Whether it conflicts with the RNA insert or vector, using existing validation logic

Remove the large table/tab currently named:

"Detected commercial restriction sites in the vector and original RNA cassette"

Do not show a full detected-site catalogue in the main workflow.

The user should select relevant sites and then verify those selected sites only.

Any detailed restriction-site analysis may remain internally available or under an optional advanced view if already supported, but it should not dominate the cloning workflow.

7. REMOVE DUPLICATE RESTRICTION SETTINGS FROM PREPARED RNA CASSETTE

The section:

"Prepared RNA cassette"

must not ask the user again for:

- Restriction-cloning mode
- Restriction enzyme/site selection

These decisions must already have been made in the Cloning Strategy section.

The Prepared RNA cassette stage must consume the previously selected cloning parameters.

Do not maintain two independent copies of restriction-cloning settings.

The Cloning Strategy step should apply the selected restriction sites directly to the RNA cassette and generate the prepared RNA construct.

The user should therefore see the result of the selected cloning strategy, not another configuration form.

8. CONTINUOUS CLONING FLOW

The current tabs:

"2. Prepared RNA cassette"
"3. Digest"
"4. Ligation and clone"

behave like separate panels and clicking them currently sends the page back to the top.

Change this behavior.

Clicking or proceeding between workflow stages must not force the user back to the top of the page.

Maintain the user's working position and workflow context.

Prefer converting these stages into a continuous downward workflow rather than independent top-level tabs.

The intended flow should look visually like:

Cloning Strategy
↓
Prepared RNA cassette
↓
Digest
↓
Ligation and clone
↓
Proceed to Final Construct Validation

Each stage should appear after successful completion of the previous stage.

Do not require the user to manually switch back and forth between separate tabs just to continue the same cloning operation.

9. PREPARED RNA CASSETTE

After the user confirms the Cloning Strategy:

Generate the prepared RNA cassette directly using:

- Selected RNA sequence
- Selected orientation
- Selected cloning method
- Selected restriction sites
- Relevant terminator setting
- Relevant stop-codon setting
- Existing annotations and metadata

Show the resulting prepared cassette.

At this stage, provide only:

Download FASTA

Do not provide GenBank, PNG, TIFF, or unrelated export formats here.

10. DIGEST

The Digest step should follow directly below Prepared RNA cassette.

Reuse the selected restriction sites from Cloning Strategy.

Do not ask the user to configure them again.

Show the resulting digest-related construct information and validation.

At this stage, provide only:

Download FASTA

if an actual updated nucleotide sequence is generated at this stage.

Do not generate redundant download buttons for information-only outputs.

11. LIGATION AND CLONE

The Ligation and clone step should follow directly below Digest.

Generate the ligated RNA construct using the existing vector + RNA cassette cloning logic.

The resulting construct should become the working final construct passed to validation.

At this step, provide:

Download FASTA

and, where the rough ligated construct map is already generated:

Download rough circular construct TIFF

The rough circular TIFF should be generated at publication-quality resolution equivalent to 600 dpi.

Do not offer PNG in this workflow.

The rough TIFF is only an intermediate preview and should be clearly distinguished from the final validated map.

12. MERGE "RNA CONSTRUCT VALIDATION" AND "FINAL CONSTRUCT"

The current workflow has separate major stages analogous to:

"RNA construct validation"

and

"Final construct"

These should no longer remain as two independent analysis sections containing repeated information.

Create one unified stage named:

"Final Construct Validation"

This single stage must combine the useful analysis currently present in both sections.

Do not repeat the same sequence checks, orientation checks, annotations, restriction-site results, or construct summary twice.

Deduplicate the analysis and show each result once in the most appropriate location.

The Final Construct Validation stage should validate the actual final ligated RNA construct.

13. FINAL CONSTRUCT VALIDATION LOCATION

The new:

"Final Construct Validation"

must not remain embedded as another internal sub-tab within the current RNA cloning page panel.

Make it a distinct workflow/tool stage accessible under:

RNA Expression Cloning

It should be placed directly under:

"RNA Expression Cloning Tool"

and should also be visible from:

- Tools window
- Cloning Workflow navigation

The user must be able to reach it:

1. Automatically after completing Ligation and clone.
2. Directly from the RNA Expression Cloning section when a valid construct is already available or uploaded.
3. From the general Cloning Workflow navigation.
4. From the Tools window.

Do not create multiple separate implementations. All navigation entries should point to the same Final Construct Validation implementation.

14. FINAL CONSTRUCT VALIDATION CONTENT

Final Construct Validation should consume the actual final ligated construct and its current metadata.

It should include the useful existing analysis from both RNA construct validation and final construct, without duplication.

At minimum, preserve relevant checks for:

- Final nucleotide sequence
- RNA insert location
- RNA insert orientation
- Construct length
- Selected cloning junctions
- Relevant restriction-site state
- RNA feature/annotation coordinates
- Promoter/terminator context where available
- Final construct integrity
- Any existing warnings already scientifically justified by the current implementation

Do not re-run or display the same analysis repeatedly in multiple cards or tables.

Where a check already exists in CloneOne, reuse it.

15. FINAL EXPORTS

From Final Construct Validation provide only:

1. Final updated sequence — .fasta
2. Annotated construct — GenBank (.gb or .gbk)
3. Final construct illustration — .tiff

The GenBank export must contain the current final construct sequence and relevant updated annotations.

The final TIFF should represent:

"Rough circular restriction-ligation product generated"

or the improved final circular construct representation derived from that data.

Generate TIFF at approximately 600 dpi / publication-quality output.

Do not provide PNG in this RNA Expression final validation output.

All exports must use the latest final construct sequence rather than stale sequence data from an earlier workflow stage.

16. FILE DOWNLOAD POLICY ACROSS THE WORKFLOW

Use the following export policy:

Intermediate sequence-generating steps:
FASTA only

Final Construct Validation:
FASTA
GenBank
TIFF

Do not add multiple file formats at every intermediate stage.

Do not generate downloads where no new sequence or construct has been created.

17. STATE AND NAVIGATION

Ensure workflow state persists correctly when moving through:

Input
→ Cloning Strategy
→ Prepared RNA cassette
→ Digest
→ Ligation
→ Final Construct Validation

Do not lose:

- RNA name
- RNA sequence
- RNA coordinates
- Selected RNA type
- RNA source taxon
- Expression host/cell system
- Restriction-cloning mode
- Selected enzymes/sites
- Vector information
- Insert orientation
- Generated construct sequence
- Existing annotations

Do not reset the workflow simply because the user moves to the next stage.

Do not scroll or redirect the interface back to the top unnecessarily after stage transitions.

18. BACKWARD COMPATIBILITY

Existing valid RNA Expression Cloning projects should continue to load where practical.

Where old session-state keys are replaced, provide a small compatibility mapping rather than breaking the workflow.

Do not remove underlying vector metadata just because "Vector record" is hidden from the GUI.

Do not remove scientific calculations still required internally simply because their visible UI has been simplified.

19. TESTING REQUIREMENTS

Inspect existing tests first and extend them rather than creating unnecessary duplicate test files.

Add or update tests for at least the following:

NAVIGATION

- RNA Expression Cloning Tool remains available.
- Final Construct Validation is visible under RNA Expression Cloning.
- Final Construct Validation is visible in Cloning Workflow.
- Final Construct Validation is visible in the Tools window.
- All entries use the same underlying implementation.

RNA SOURCE TAXON

- RNA source taxon appears before RNA category.
- Downstream RNA categories respond correctly to taxon selection.

EXPRESSION HOST

- Host/cell-system choices reuse supported host definitions from Protein Sequence Analysis.
- E. coli remains available.
- Other supported expression systems are exposed where applicable.

CASSETTE PREPARATION

- RNA cassette name field is removed.
- Existing Gene / CDS sequence name is reused.
- Promoter/terminator table is removed from cassette preparation.
- Terminator and stop-codon controls remain where biologically appropriate.

PROMOTER/TERMINATOR

- Predicted promoter and terminator heading appears after Input Summary.
- Existing prediction data appears there.
- The same table is not duplicated elsewhere.

CLONING STRATEGY

- Vector record is hidden from GUI but remains available internally.
- CDS orientation evidence is removed from the visible RNA workflow.
- Restriction-cloning mode appears before restriction-site selection.
- Single- and double-restriction modes work correctly.
- Only selected restriction sites appear in the verification table.
- The old "Detected commercial restriction sites in the vector and original RNA cassette" table is removed from the main workflow.

WORKFLOW

- Restriction settings are not repeated in Prepared RNA cassette.
- Prepared RNA cassette uses selections from Cloning Strategy.
- Prepared RNA cassette → Digest → Ligation flows downward without redirecting the page to the top.
- Ligation passes its exact construct sequence to Final Construct Validation.

EXPORTS

- Intermediate generated constructs expose FASTA only.
- Rough circular ligation output can generate TIFF at approximately 600 dpi.
- Final Construct Validation exports FASTA, GenBank, and TIFF.
- Final exports use the latest construct sequence and annotations.
- PNG is not exposed in this workflow.

FINAL VALIDATION

- Existing RNA construct validation and final construct analyses are merged.
- Duplicate analysis is removed.
- RNA coordinates, orientation, annotations, and cloning junctions remain correct.
- Final validation works when reached directly with an appropriate construct input.
- Final validation also works when reached automatically after Ligation.

STATE

- RNA name, sequence, taxon, host, restriction settings, vector, insert, and annotations persist across workflow stages.
- No stale sequence data is used after construct generation.

20. IMPLEMENTATION REQUIREMENTS

Before writing the patch:

1. Inspect the current RNA Expression Cloning implementation.
2. Identify the actual shared host-system data used by Protein Sequence Analysis.
3. Identify the current RNA cassette state model.
4. Identify how restriction-cloning selections are stored.
5. Identify why the Prepared RNA cassette, Digest, and Ligation tabs reset/scroll the page.
6. Identify the existing RNA construct validation and final construct implementations.
7. Identify shared FASTA, GenBank, and TIFF export utilities.
8. Reuse these components rather than creating parallel versions.

Make the smallest maintainable patch that satisfies the requirements.

Do not reset CloneOne to another version.

Do not rewrite unrelated modules.

Do not remove internal scientific metadata merely to simplify the visible GUI.

After implementation report:

- Root causes identified
- Files changed
- Navigation changes
- Workflow changes
- State-management changes
- Export changes
- Tests added/updated
- Full relevant test results
- Any remaining limitations

Do not claim the patch is complete until the relevant tests pass.