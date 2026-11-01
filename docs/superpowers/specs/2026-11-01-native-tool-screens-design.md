# Native tool screens for CloneOne for Mac: design specification

Status: draft for owner review. It authorizes no implementation until the owner approves it.
Date: 1 November 2026. Repository: `CloneOne`, starting from `develop` = `main` = `63c1428`.
Work branch: `feature/native-tools`.

## 1. Intent

The Mac app runs CloneOne's tool screens as Streamlit pages inside a web view driven by a private local
engine. It works, but every interaction is a round trip to a web server that re-runs the whole page: measured
on this Mac, a tool page takes 2.8–4.8 s to appear and about 2.8 s to settle after each click, the engine is a
second process that must be started, watched and restarted, and the web view brings 456 MB of QtWebEngine
into a 752 MB bundle. The owner's verdict after using it: "the streamlit processing is not good, we should
convert into fully macOS app".

Success means every tool is an ordinary Mac screen in the same window as the library: it opens at once, a
click responds immediately, long calculations run without freezing the window, and nothing in the app needs a
web server. The scientific results must not change.

## 2. What the owner decided

- **Convert to native Qt screens, tool by tool** (chosen over one big release and over converting only the
  simple tools). Each slice ships a working app: a converted tool opens natively, the rest keep running on the
  Streamlit engine until their turn.
- The engine, the web view and the Streamlit dependency leave the app only when the last tool is converted.
- The web application keeps working exactly as it does today. It is CloneOne's public product and is not
  touched beyond moving pure helper functions out of UI modules.

## 3. Goals

1. Each converted tool opens in under 200 ms and reacts to a click without a visible wait.
2. The science is unchanged: the same functions produce the same numbers, tables, figures and files as the
   web app, from the same inputs.
3. Results are saved into the library through the Save sheet, with the same links and history as today.
4. The window never freezes: a calculation runs on a worker thread, with a progress indicator and a Cancel.
5. A converted tool needs no engine. With every tool converted, the app no longer starts one.
6. Every tool keeps its scientific guardrails: the warnings, the "Method and references" text and the
   limitations wording are carried over word for word.

## 4. Non-goals and anti-goals

- **Not** a redesign of the tools. Same inputs, same settings, same results, same wording. A tool screen may
  be laid out to suit a window instead of a web page, but nothing is added, removed or renamed.
- **Not** a change to the scientific code. Modules under `cloneone/services`, `cloneone/core` and the root
  science modules are reused as they are; where a pure helper sits in a UI module it is moved, not rewritten.
- **Not** a change to the web app's behaviour. Its tests must keep passing untouched.
- **Never** a second implementation of a calculation. If a native screen needs a value, it calls the same
  function the web page calls.
- **Not** a port of Streamlit's state model. Native screens hold their state in the widget tree.

## 5. The shape of a native tool screen

Every tool screen is a `QWidget` built from the same parts, so they look and behave alike:

| Part | What it is | Reused by |
|---|---|---|
| Header | Tool name, one-sentence description, **Reset** | all |
| Input | The library item the tool was opened with, plus a picker to choose another; the same size limits | all |
| Settings | A form of plain controls (dropdowns, numbers, checkboxes) in a bordered group | all |
| Run | One primary button; runs on a worker thread with progress and Cancel | all |
| Results | Tables, figures, sequence boxes, metrics — filled in when the run finishes | all |
| Save | One **Save … to library** button per output, opening the existing Save sheet | all |
| Method | A collapsible section with the limitations text and the reference links | all |

New shared widgets (in `cloneone/desktop/tools/`):

- `ToolScreen` — the frame above, with `build_settings()`, `run(inputs, settings)` and `show_results()` to fill in.
- `ResultTable` — a sortable table from a list of rows, with the same columns as the web table, and a CSV export.
- `FigureView` — renders the SVG that `visualization.py` already produces, with zoom to fit and a PNG export.
- `SequenceBox` — monospace sequence with selectable, copyable text (this also fixes the viewer's Sequence tab,
  which cannot select or copy today).
- `MetricRow` — the figure-and-label row the web pages use for counts and percentages.
- `NoticeBar` — the scientific warnings and info messages, in CloneOne's colours.

## 6. How a tool is converted

For each tool, in this order:

1. **Read the web screen** and list: its inputs, its settings, the functions it calls, every output, every
   warning and every export.
2. **Move pure helpers** (CSV/FASTA builders, row builders) from the UI module into a service module, with the
   web page importing them from their new home. No behaviour change; the web tests prove it.
3. **Write the native screen** against those functions.
4. **Test** it: the native screen and the web page, given the same input and settings, produce the same rows,
   the same exported bytes and the same warnings.
5. **Route the tool** to the native screen in the tool pane; the engine is no longer used for it.

## 7. Order of conversion

| Slice | Tools | Why here |
|---|---|---|
| N1 | Framework + **ORF Finder** | ORF Finder exercises every part: settings, table, selection, sequence box, two exports, hand-off |
| N2 | Translate, Complement and Reverse, Protein Sequence Analysis | the rest of the Sequence group |
| N3 | Find Restriction Sites & Map, Illustrate Plasmid/Vector | figures (SVG) and the plasmid map |
| N4 | Design Primers, CRISPR-Cas Guide RNA and PAM Finder | long calculations on a worker thread |
| N5 | Eukaryotic CDS & Transcript Analysis, Protein Targeting, Cassette Validator | the Eukaryotic group |
| N6 | Cloning Strategy, Genome Integration, CRISPR-Cas Systems | the three guide pages (text and figures only) |
| N7 | Design and Generate Plasmid/Vector, RNA Expression Cloning | multi-step, but single-screen |
| N8 | CDS Expression Cloning | five steps, hand-offs, AI review, ZIP report |
| N9 | Sequenced Construct Validation | four verification modes, alignments, PDF/ZIP export |
| N10 | Remove the engine, the web view and Streamlit from the app | the bundle loses QtWebEngine (~456 MB) |

Each slice ends with a working, installed app.

## 8. Running a calculation

- The run happens on a worker thread (`cloneone/desktop/worker.py`), never on the window's thread.
- While it runs: the Run button becomes **Cancel**, a progress bar shows, and the rest of the window stays usable.
- A failure shows the message the science raised, in the same words the web app shows, in the screen's notice bar.
- The existing `guarded_operation` size and time guards still apply.

## 9. Saving results

Unchanged from today: each output has a **Save … to library** button that opens the Save sheet, which stores
the file in the chosen folder with its tags, notes, links to the inputs and the history line. The pending-result
folder and the Unsaved results section stay as they are, so a result is never lost if the app closes.

## 10. Testing

- Every native screen has tests that drive it with `pytest-qt`: settings, run, results, exports, errors.
- **Parity tests**: for the same input and settings, the native screen's table rows and exported bytes equal
  the web page's, which is driven by Streamlit's `AppTest` in the same test. A difference fails the test.
- The web app's existing tests (715 today) must keep passing, untouched.
- No test may touch the owner's real home; the temporary-HOME fixture stays.

## 11. What the owner sees after each slice

A rebuilt, installed app in which the converted tools open instantly and natively, and the rest behave as
before. The owner is told which tools changed and what to try.

## 12. Risks

| Risk | Handling |
|---|---|
| A native screen quietly differs from the web one | parity tests on rows and exported bytes |
| A long calculation freezes the window | worker thread; the tool screen tests assert the window stays responsive |
| A pure helper moved out of a UI module breaks the web app | the web tests run in the same slice |
| The two big workflows carry hidden state | they are last, after every shared part exists |
| The app grows a second code path for the same science | native screens call the same functions; no calculation is copied |

## 13. Left to the builder

- The exact widget for each setting, as long as it offers the same choices as the web control.
- How a screen arranges its sections vertically, as long as the order of sections is the web order.
- Whether a result table is scrolled or paged.
