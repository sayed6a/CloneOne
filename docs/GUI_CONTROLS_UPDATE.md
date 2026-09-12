# CloneOne v1.3.0 — GUI controls update

This is a focused update against the delivered **RNA Workflow Update** source ZIP. Version **1.3.0** is retained. The previous RNA and Final Construct Validation changes are included in the updated source archive.

## Baseline and installation

Required patch baseline: `CloneOne_v1.3.0_RNA_Workflow_Update.zip`, SHA-256:

```text
14d5b1fde415bf676d9cf67d12066aeaac2d5993950c298cde0e82fafe842168
```

The baseline contained 292 files and its preceding suite passed 572 tests. The patch is incremental against that exact source, not the original v1.3.0 release or a differently merged branch. Check your working-tree changes before applying it. Run these commands from the CloneOne directory containing `pyproject.toml`, `app.py` and `cloneone/`:

```bash
cd ~/CloneOne_project/CloneOne
source .venv/bin/activate
git status --short
git switch -c update/gui-controls-v130
git apply --check ~/Downloads/CloneOne_v1.3.0_GUI_Controls_Update.patch
git apply ~/Downloads/CloneOne_v1.3.0_GUI_Controls_Update.patch
python -m pytest -q
```

Run `git apply` only if the preceding check succeeds. If it fails, stop and compare the current source with the named baseline; do not force the patch, skip files or apply rejected fragments. Save or commit unrelated local work before integrating changes. The supplied source ZIP is also available for inspection or a fresh checkout; do not unpack it over unreviewed local edits. Restart an existing Streamlit process after applying the patch. No new dependencies are required; Streamlit remains pinned to **1.62.0**.

## Implemented behavior

| Area | Behavior |
|---|---|
| Language location | One 156-pixel dropdown in a full-width shared header, aligned right, before the existing page header/content. Its label is visually collapsed but retained for accessibility. Options display English, Deutsch and 简体中文. |
| Global availability | The shared application shell covers Home, Tools, Resources, Support, Basic Tools, Cloning Workflow, RNA stages, Post-application Tools and all 15 direct tool routes. A standalone workbench uses the same renderer; an embedded workbench does not duplicate it. |
| Language rerun | The existing `cloneone_language` widget state is written by Streamlit before a full application rerun. The page is rebuilt through the existing `i18n.py` wrapper and catalogues. There is no hard browser reload, fragment-only update, network translation or word-replacement script. |
| Work preservation | Current routes, supported workflow stages, DNA/RNA/protein documents, parsed upload bytes/metadata, canonical host settings, generated analyses and manual construct edits remain in the current session. Language changes do not call navigation or data-reset callbacks. |
| Theme controls | The CloneOne Theme radio is removed. The native Streamlit menu launcher and its popover are suppressed because they also expose appearance choices. No replacement Theme/Appearance selector is added. |
| Theme state | A legacy `cloneone_theme` value is discarded during shell rendering; clear-all no longer preserves it. An unused navigation preference constant is removed. No CloneOne theme cookie, query parameter, local-storage setting or theme configuration was found. |
| Automatic appearance | Native Streamlit app/sidebar color schemes remain active. Custom styles resolve light/dark colors in CSS rather than depending on a Python theme snapshot. CSS system colors provide a fallback; existing font hierarchy is retained. Native inputs, alerts, tables and select popovers retain Streamlit's styling. |
| Viewers and highlights | Unannotated DNA/protein text and coordinate labels have matched theme-aware foregrounds/backgrounds. Colored ORF and sequence highlights keep explicit readable foregrounds. Restriction-table headers and expression-figure foregrounds are repaired. |
| Responsive header | The dropdown sits in normal document flow, with right alignment, wrapping, maximum-width constraints and a 44-pixel touch target. It does not float over the logo, navigation or sequence editors. Existing narrow-screen layout rules remain in place. |

The native framework menu suppression also removes its Rerun, Print, recording and developer/cache entries from the visible application interface. CloneOne's own navigation, reset, support and export controls continue to work. The framework's theme implementation is retained, allowing browser/system or deployment appearance to style the app without an in-app appearance selector.

## Rerun defects found and repaired

1. The cloning-data reset prefix matched the workbench's Back and Clear button keys. Removing those trigger values after rendering could invoke their callbacks on the next rerun. The two shell buttons now have keys outside biological reset prefixes.
2. The legacy pasted-record adapter supplied a new temporary source ID on each render. This changed the GOI request identity even when the DNA and settings were unchanged, discarding results. The shared input-summary adapter now retains the corresponding document in the current session while its full sequence/annotation/provenance content is unchanged. Only the temporary internal ID is excluded from that comparison. Real DNA or annotation changes still invalidate the cached document and dependent results.
3. Some translated enzyme identifiers were incorrect, including identical German labels for NheI and NdeI. The shipped German/Chinese catalogues and curated overrides now retain the exact enzyme names (12 German and 19 Chinese corrections). The localization mechanism itself is reused.

## Files changed

| Files | Purpose |
|---|---|
| `cloneone/ui/preferences.py`, `cloneone/ui/application.py` | Shared compact header, full-rerun widget placement, automatic appearance and suppression of duplicate framework appearance controls. |
| `cloneone/deployment.py`, `cloneone/ui/navigation_state.py` | Remove obsolete theme-state preservation. |
| `cloneone/ui/workbench.py`, `cloneone/ui/sequence_input.py` | Reuse the header in standalone launches; preserve shell triggers and unchanged input identity across reruns. |
| `cloneone/ui/basic_style.py`, `cloneone/ui/showcase.py` | Use shared responsive color variables in existing local styles. |
| `cloneone/ui/orf_common.py`, `cloneone/ui/restriction_mapper.py`, `cloneone/ui/translate.py`, `visualization.py`, `expression_visualization.py` | Correct viewer, highlight and table contrast without changing scientific calculations or illustration layouts. |
| `cloneone/data/ui_de.json`, `cloneone/data/ui_zh.json`, `cloneone/data/ui_curated.json` | Preserve exact restriction-enzyme names and distinct selector values. |
| `tests/test_gui_controls_revision.py` | New shared-shell, rerun, route, state, catalogue and contrast regressions. |
| `tests/test_ui_preferences_comments_revision.py`, `tests/test_stage9_scientific_guides_v2145.py`, `tests/test_frontend_v2123.py`, `tests/test_stage2_shell_v2137.py` | Update intentional preference/order/theme-style expectations. |
| `README.md`, `CHANGELOG.md`, `docs/INPUT_HOST_INTERFACE_UPDATE.md`, `docs/UI_TRANSLATION_PROVENANCE.md`, `docs/GUI_CONTROLS_UPDATE_PROMPT.md`, `docs/GUI_CONTROLS_UPDATE.md` | Current instructions, implementation brief, scope, provenance and handoff. |

## Verification

- **614 tests passed** in the complete offline suite, including **42 new regression cases**.
- **69 focused GUI/localization/navigation tests passed** after the final appearance-control change.
- Checks exercise all 15 actual direct routes and 10 main/workflow surfaces, plus complete language reruns in English, German and Chinese.
- Actual application checks retain translated DNA results and frame selection, GOI designs and host settings, RNA plans/cassettes, protein analysis results, and edited final constructs with stale-translation warnings.
- Parsed DNA/RNA/protein upload bytes and metadata are checked. Real DNA and annotation changes still invalidate the relevant state.
- Theme tests check the native-menu suppression rules, right-aligned/wrapping header structure, palette contrast, readable highlights, and native-widget style inheritance. They do not constitute browser screenshots.
- Patch applicability, post-apply file equality, delivered archive checksums and exact command outputs are recorded in `CloneOne_v1.3.0_GUI_Controls_Verification.json`.

The verification environment uses Linux, Python 3.12.14, Streamlit 1.62.0 and pytest 9.1.1. No new scientific algorithm or biological prediction was introduced; existing scientific regressions were rerun as part of the full suite.

## Limits and browser review

Live Chrome, Edge, Safari/WebKit, Mac/Linux desktop theme toggles and physical mobile devices were not exercised in this environment. Streamlit AppTest validates Python UI/state behavior and layout declarations; it does not measure rendered pixels or client-side menu behavior. Check a desktop window and a narrow window in light and dark appearance before public deployment, including switching the system appearance while the page is open.

The header remains at the top of each page and scrolls with the page. Standalone figure/sequence iframes may retain a light canvas with an explicit dark foreground; exported scientific artwork retains its established colors. CSS integration with Streamlit's native menu uses the pinned 1.62.0 DOM selectors and should be reviewed when upgrading Streamlit.

Only state received by the server can be verified here. Browser-only, unsubmitted form edits and file-picker interactions were not simulated. A disconnected session or deliberate browser hard reload retains Streamlit's existing session-lifetime limitations. Catalogue coverage is unchanged apart from enzyme corrections: uncatalogued strings fall back to English, longer translations remain machine-assisted, and scientific export schemas retain their established language.

## Implementation references

The widget-triggered top-to-bottom rerun and session lifecycle follow [Streamlit's Session State documentation](https://docs.streamlit.io/develop/api-reference/caching-and-state/st.session_state). CSS appearance avoids the documented timing limitations of [`st.context.theme`](https://docs.streamlit.io/develop/api-reference/caching-and-state/st.context). Color selection uses [`light-dark()` and inherited `color-scheme`](https://developer.mozilla.org/en-US/docs/Web/CSS/Reference/Values/color_value/light-dark), with system-color fallbacks for older browser support. The implementation was also checked against the installed Streamlit **1.62.0** source, rather than assuming the latest documentation exactly matches the pinned release.
