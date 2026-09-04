# CloneOne 2.19.0 update patch

This overlay updates the supplied CloneOne 2.18.1 source to 2.19.0. It contains
only changed/new project files; it does not contain a virtual environment,
cache, user sequence, generated analysis result or bundled vector/biological
part database.

## Apply on macOS

1. Confirm the current application reports CloneOne 2.18.1 and make a backup or
   commit the current source.
2. Put `CloneOne_v2.19.0_update_patch.zip` in
   `/Users/sayedabdullah/Downloads`.
3. Overlay the patch onto the existing project:

   ```bash
   cd /Users/sayedabdullah/Downloads
   unzip -o CloneOne_v2.19.0_update_patch.zip -d CloneOne
   cd CloneOne
   ```

4. Refresh the active environment so the declared PDF dependency is installed,
   then run the regression suite:

   ```bash
   source .venv/bin/activate
   python -m pip install -e ".[dev]"
   python -m pytest -q
   ```

   The verified result for this source is `402 passed`.

If the local project has edits to any file in the patch, review/merge those
changes first instead of blindly overwriting them. The clean-source archive is
available as a fallback for a fresh installation.

## Functional scope

- Basic Tools now has Prokaryotic Analysis and Eukaryotic Analysis selectors,
  each retaining Sequence Analysis, Primer and Mapping, and Molecular Design.
- Shared protein, primer, mapping, plasmid-design and CRISPR tools use the same
  implementations in both biological groups.
- The single Cloning Workflow remains available for E. coli, yeast,
  *Komagataella phaffii* (Pichia), insect and mammalian expression contexts.
- New Eukaryotic CDS & Transcript Analysis supports declared CDS/cDNA,
  transcript/mRNA and annotated/unannotated genomic input with explicit manual
  translation.
- New Protein Targeting & Secretion Analysis reports transparent motif/region
  candidates without claiming model-based localization.
- New Eukaryotic Expression Cassette Validator applies purpose-aware transient,
  integrating, episomal/shuttle and baculovirus-transfer checks to
  coordinate-assigned user annotations.
- New-tool analyses export branded CSV. A protein FASTA appears only after
  explicit translation generates a new protein sequence.

See `CHANGELOG.md` and
`docs/CLONEONE_UI_EXPORT_IMPROVEMENT_PROMPT.md` for the complete release scope
and acceptance rules.
