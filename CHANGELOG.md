# Changelog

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
