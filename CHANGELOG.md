# Changelog

## CloneOne 2.2.0 - expression workflow and report cleanup

### Added

- Explicit start-codon control with an ATG normalization option and a traceable start-codon change record.
- A single pre-tag control to remove the target terminal stop codon before C-terminal tags/components.
- Clear warning/blocking when a C-terminal tag is selected while a native target stop codon remains.
- One-step expression design + codon optimization workflow with separate Input and Output sections.
- Final CDS highlighting for start-codon changes, host-fit codon changes, N-terminal additions, C-terminal additions, and stop-codon changes.
- Uniform expression ZIP export containing DNA FASTA, protein FASTA, PDF report, modification CSV, JSON summary, and optional purification/buffer guidance.
- Tests covering ATG start normalization, C-terminal stop handling, tag placement, and ZIP report contents.

### Changed

- Simplified expression-design wording, including `Grand average of hydropathy (GRAVY)` and `Theoretical isoelectric point (pI)`.
- Main output now focuses on the final color-coded sequence and protein expression profile.
- Purification/buffer guidance and the full modification log moved to optional details while remaining in exported reports.
- `Change poor-fit codons only` now preserves a complete change audit trail instead of losing changes made in an intermediate sequence.
- PDF tables now use wrapping paragraph cells and repeated headers to prevent overlapping text in long report cells.

### Scientific behavior

- Start-codon normalization is intentionally separate from synonymous codon optimization. CloneOne does not silently reinterpret GTG/TTG as ATG.
- The `poor-fit codon` mode remains a transparent host-preference heuristic, not a formal rare-codon frequency database.

## CloneOne 2.1.0 — engineering and portability release

### Added

- Cross-platform `cloneone --doctor` environment/dependency report.
- `cloneone --version`, `--no-browser`, and `--port` CLI options.
- GitHub Actions test/build matrix for Windows, macOS and Linux using Python 3.12.
- Shared VS Code Python/testing settings and extension recommendations.
- `.gitignore`, `.gitattributes`, and `.editorconfig` for repository hygiene.
- Development setup and Git workflow documentation.
- Tests for CLI workbench discovery and package/version consistency.

### Changed

- CLI now launches the packaged `cloneone/ui/workbench.py` instead of relying on top-level `app.py`.
- Package version promoted from `2.0.0a1` to `2.1.0`.
- Setuptools package discovery now automatically includes future `cloneone.*` subpackages.
- `pyproject.toml` is explicitly documented as the authoritative dependency source.
- User-facing application/report labels updated to CloneOne v2.1.
- Source launchers now use safe `pathlib`/`runpy` behavior rather than `exec(open(...))`.

### Removed

- Generated `_report_render/` content from the source distribution.
- Obsolete `CloneOne_v1_6.py` launcher.

### Scientific scope

CloneOne 2.1 intentionally does **not** alter the underlying prototype scientific heuristics inherited from the v1.6 workbench. Codon presets, sequence-design heuristics, signal/TM screening, and expression guidance should be curated and scientifically validated in separate releases before being treated as experimentally predictive.
