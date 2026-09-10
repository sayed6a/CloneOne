# Input, host and interface revision — validation record

Validation date: **9 September 2026 (UTC)**. Project version: **1.3.0**, unchanged. The existing 12-entry GOI donor list is unchanged.

## Baseline and reproducibility

This revision starts from `CloneOne_v1.3.0_Scientific_Expression_Update.zip`, SHA256 `db2964b1713e4f6c268f6e8daef607ff89d9cf1467b83eba679bbc71796d419e`. A clean extraction passed **480 tests in 28.19 seconds**. Its 255 source/documentation files were inventoried before application edits. The audit and implementation prompt are included in the distribution.

The new patch is generated against that exact source. Its final dry run and application succeed on a separate clean extraction; the resulting source files are compared byte for byte with the packaged source. The unchanged historical `CloneOne_environment_report.json` and `.txt` are retained in the source ZIP. They describe an earlier environment, not this validation run.

## Automated results

| Check | Result |
|---|---|
| Clean delivered baseline | 480 passed in 28.19 seconds |
| Updated suite in the applied-patch verification tree | **512 passed in 31.47 seconds** |
| Tested implementation versus final implementation | SHA256 comparison passes for the recorded Python, TOML, JSON and lock files |
| Final patch against a fresh baseline extraction | `git apply --check` and `git apply` succeed; final files match byte for byte |
| Whitespace/error check | `git diff --check` passes |
| Lockfile consistency | `uv lock --check --offline` passes; 56 packages resolved |
| Declared project and lockfile versions | Both remain 1.3.0 |
| GOI donor choices | All 12 existing entries remain identical |

The full suite includes scientific service regressions and Streamlit AppTest coverage. The new cases exercise metadata and editable identity, forward/reverse/alternative-start and ambiguous CDS inputs, recipient resolution and custom-host provenance, coding-integrity checks, sequence-bound HMMER imports, protein-to-DNA handoffs, translation preservation, language persistence, guide/main navigation state, and mocked threaded comment writes. Previously delivered RNA, transcript, Sanger-indel, restriction, cloning and annotated-CDS tests remain in the suite. Some UI assertions were updated to reflect intentionally changed labels and navigation.

The recorded test command was `python -m pytest -q` in the applied-patch tree, with the task's dependency directory prepended to `PYTHONPATH`. The test output is in `input_host_interface_tests.txt`; package versions are in `input_host_interface_environment.json`. The test-code hash record is `input_host_interface_tested_code_sha256.json`. Final prose and packaging records were added after the full suite; the tested implementation files were unchanged.

This is a source-environment test, not a fresh installation from the complete lockfile. Lockfile consistency was checked separately. The installation guide includes both editable-install and frozen-lockfile commands for the user's environment.

## Browser and interface scope

A local Chromium 136.0.7103.25 smoke check, driven with Playwright 1.52 at a **390 × 844 touch viewport**, exercised Home-to-Tools navigation, the responsive header/navigation, sidebar theme selection and dark-mode foreground/background styling. The narrow header had no horizontal clipping and the main navigation used a two-by-two layout.

The final selected-control contrast adjustment was checked against the installed Streamlit component markup and is included in the tested code hashes; it was not followed by another complete browser capture. The final suite's Streamlit UI tests check canonical host values, language persistence, guide parent routes and main-section resets. These tests do not establish how every browser renders CSS or manages scrolling.

A full desktop route pass, Safari/WebKit, physical mobile Chrome/Safari/Edge devices and full Chinese font rendering were **not verified**. Later browser setup could not be completed after the runtime reset; its subsequent download was cancelled before network approval. No claim of all-browser certification is made. German and Chinese core labels/warnings were curated, but the longer machine-assisted educational translations have not received a complete professional bilingual review.

## External services and scientific scope

Comment tests use mocked service responses, including concurrent Git write conflicts, moderation and reply visibility. No remote comment was posted. The SQL migration was not executed on a live Supabase installation. Server configuration and deployment remain the operator's responsibility.

Native external-model files and sequence-bound evidence contracts were tested with software fixtures. SignalP, InterProScan, HMMER, CDD, Infernal and tRNAscan-SE models were not run as part of this release validation. The application imports evidence; it does not manufacture trained-model predictions. No user sequence was submitted to an external model or translation service.

Passing software tests does not establish expression yield, secretion, membrane topology, folding, extraction success or absence of all introns. Those interpretations retain the evidence boundaries described in `../EXPRESSION_SCIENTIFIC_RATIONALE.md`.

The older unprefixed validation files in this directory are retained as historical evidence for the prior scientific-expression update. Use this record and the `input_host_interface_*` files for the current revision.
