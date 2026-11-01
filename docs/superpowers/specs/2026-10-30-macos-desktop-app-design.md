# CloneOne for Mac: design specification

Status: draft for owner review. It authorizes no implementation until the owner approves it.
Date: 30 October 2026. Visual preview approved by the owner: https://claude.ai/artifact/3Z2dFAZ74BzvKaEF1CTp36 (four screens).
Repository: `CloneOne`, starting from `develop` = `main` = `10d129c`. Work branch: `feature/macos-desktop`.

## 1. Intent

CloneOne today is a Streamlit web application. Its public beta keeps every sequence in memory and has no
place to keep work: the Project Directory is switched off, and `cloneone/storage/project.py` is a 17-line stub.
The owner wants a macOS application that works like the desktop programs biologists already know, with
Geneious Prime and UGENE as the reference: a library of folders on the left, the items in the chosen folder,
a viewer for the selected item, and a permanent place on the Mac where sequences and tool results are saved.

Success means a wet-lab scientist can keep a cloning project in CloneOne on their Mac: import the vector and
insert, run CloneOne's tools on them, save every result next to its inputs with a record of how it was made,
and find it again later, in Finder as well as in the app.

## 2. What the owner decided

- Build a macOS app of CloneOne, with Geneious Prime and UGENE as the standard for how the workspace works.
- It must have a directory (folder tree) and a place for saving sequences.
- The four-screen preview is approved: library window, running a tool, the save sheet, and the library folder on disk.
- No option may repeat within a screen. Each action has exactly one place (section 6).
- Approach: option 2 of three (section 5). The library window is built with Qt (PySide6). CloneOne's existing,
  tested tool screens are shown inside the window with Qt's web engine.
- 30 October 2026: the app is for the owner's Mac only for now. Sharing with other people (Developer ID signing,
  Apple notarization, Intel builds, Qt/Chromium licence review) comes later if wanted.
- 30 October 2026: Claude may run pytest during the build and report the results.

## 3. Goals

1. A Qt main window matching the approved preview: toolbar, folder sidebar, item list, viewer with tabs, inspector,
   status bar.
2. A library stored as ordinary folders and files, by default `~/Documents/CloneOne Library`. Files are GenBank,
   FASTA, EMBL, SnapGene and AB1, readable by other programs.
3. Every CloneOne tool opens inside the window, one screen per tool, starting with the selected library item.
4. Every file a tool produces can be saved into the library with links to its inputs and a history entry.
5. A `CloneOne.app` that the owner opens from Applications, with no terminal step.
6. The public Streamlit web app behaves exactly as today when the desktop mode is off.

## 4. Non-goals and anti-goals

Non-goals for this version:
- Rewriting any tool screen natively in Qt. Tools remain the existing Streamlit screens.
- Any change to scientific calculations, parsers or validation rules.
- Windows or Linux builds. Qt is cross-platform, but only macOS on Apple silicon is built and checked.
- Dark appearance. The window uses the light appearance from the preview.
- Languages other than English in the Qt window. The existing German and Chinese tool translations stay in the
  web app only.
- Courses and Guides (separate branch `courses-guides-mega-patches`), FAQ and comments, pricing and contact pages.
- Cloud sync, several people editing one library at the same time, Mac App Store distribution.

Anti-goals (the work fails if any of these happen, even if the app runs):
- A tool gives a different scientific result in the app than on the web.
- A user file is deleted, overwritten or moved without the user choosing it. Deleting always goes through Trash.
- Library data becomes readable only by CloneOne.
- An option appears twice on one screen.
- The app sends sequences or results anywhere off the Mac.

## 5. Approaches considered

1. Library window drawn with the macOS built-in web engine (pywebview), tools inside it. This is the lightest
   download and reuses the preview code directly. Not chosen.
2. **Chosen:** a Qt (PySide6) library window with native-style tree, tables and painted maps. CloneOne's tool
   screens are shown in a Qt WebEngine view. Trade-offs the owner accepted: about 400–600 MB app size, because Qt
   ships its own Chromium engine; the preview has to be redrawn in Qt; tool panels keep CloneOne's web look.
3. Rebuild every tool natively in Qt, as UGENE does. Rejected: it rewrites about 13,000 lines of tested tool
   screens, and the earlier Reflex migration stalled at "partial migration candidate" for this reason.

Sheets in this document mean window-modal dialogs. They are not Qt "sheet" windows: such a window never
becomes the key window on macOS, so its fields cannot be typed into. They open as window-modal panels.

## 6. One place for every action

| Action | Its only place |
|---|---|
| Import files | Toolbar **Import** (dragging files from Finder onto a folder does the same) |
| Create a sequence by pasting or typing | Toolbar **New sequence** |
| Create a folder inside the selected project or folder | Toolbar **New folder** |
| Create a project | Sidebar footer **New project** |
| Open a tool | Toolbar tool groups (section 8). Each tool appears once |
| Search the library | Toolbar search field |
| Switch the viewer | Viewer tabs: Map, Sequence, Features, History (for AB1 reads: Trace, Base calls, Features, History) |
| Star or unstar | Star column in the item list |
| Rename, duplicate, move to Trash | Right-click menu on an item in the list |
| Move items to another folder | Drag them from the item list onto a folder in the sidebar |
| Show in Finder, Export | Inspector |
| Edit tags and notes | Inspector |
| Put back, Empty Trash | Shown only while Trash is selected |
| Save a tool result | The Save sheet that opens when a tool produces a file (section 10) |
| Library location | CloneOne › Settings… |

The macOS menu bar keeps only the standard menus: CloneOne (About, Settings, Hide, Quit), Edit (undo and
clipboard for text fields), Window and Help. File and Tools menus would repeat the toolbar, so they are left out.
Keyboard shortcuts attach directly to the toolbar actions.

Inside a tool screen, the desktop mode removes everything the window already provides: the sidebar (Back to
Home, All Basic Tools, Clear all session data, Related tools), the page header and related-tools footer, the
language selector, file uploads and paste boxes (replaced by library pickers, section 9), and the "Session upload
use" caption. A tool's own Reset button and its own workflow steps stay, because they exist nowhere else.

## 7. Window layout

As in preview screen 1:
- **Toolbar:** Import, New sequence, New folder | Sequence, Primers, Digest, Plasmids, Cloning, CRISPR,
  Eukaryotic, Verify, Guides | search. Groups with one tool open it directly. Groups with several show a menu when clicked (no arrow is drawn).
- **Sidebar:** "On this Mac": the library, its projects and their folders as a tree with item counts. "Smart
  folders": Recent (opened or changed in the last 7 days), Starred, Trash. "Unsaved results" appears only while
  tool results are waiting. Footer: New project.
- **Item list:** star, name with type icon, type, length, modified, description. Sortable columns. Multiple
  selection is allowed for moving and trashing.
- **Viewer** (below the list, split with a draggable divider): the tabs from section 6.
- **Inspector** (right): properties, where the file is saved, linked items (click to open), tags, notes. While a
  tool is open, the tool pane takes the inspector's place (section 9).
- **Status bar:** item count of the selected folder, "Every change is saved to disk automatically", library path.

An empty folder shows the drop area from the preview. The first launch with an empty library shows one
call to action, "Create your first project", which uses the same action as the sidebar footer.

## 8. Tool catalogue

Each tool appears once. GOI Optimization and Final Construct Validation are steps inside CDS Expression
Cloning, and RNA Final Construct Validation is a step inside RNA Expression Cloning. They are reached
through those workflows and not listed again.

| Toolbar | Entry | Engine route (desktop) | Handler |
|---|---|---|---|
| Sequence | ORF Finder | `orf-finder` | `orf_finder` |
| | Translate | `dna-translation` | `dna_translation` |
| | Complement and Reverse | `reverse-complement` | `reverse_complement` |
| | Protein Sequence Analysis | `protein-analysis` | `protein_analysis` |
| Primers | Design Primers | `primer-design` | `primer_design` |
| Digest | Find Restriction Sites & Map | `restriction-sites` | `restriction_sites` |
| Plasmids | Illustrate Plasmid/Vector/Multiple CDS | `plasmid-map` | `plasmid_map` |
| | Design and Generate Plasmid/Vector | `plasmid-design` | `plasmid_design` |
| Cloning | CDS Expression Cloning (GOI Optimization → GOI Cloning → Final Construct Validation → Suggested Cloning Primers → AI Review) | new `cds-expression-cloning` | `workbench.py` with `workflow_tabs` = GOI Optimization Tool |
| | RNA Expression Cloning (cloning → RNA Final Construct Validation) | `rna-expression-cloning` | `rna_expression_cloning` |
| CRISPR | CRISPR-Cas Guide RNA and PAM Finder | `crispr-guide-finder` | `crispr_guide_finder` |
| Eukaryotic | Eukaryotic CDS & Transcript Analysis | `eukaryotic-sequence-analysis` | `eukaryotic_sequence_analysis` |
| | Protein Targeting & Secretion Analysis | `protein-targeting` | `protein_targeting` |
| | Eukaryotic Expression Cassette Validator | `eukaryotic-cassette-validator` | `eukaryotic_cassette_validator` |
| Verify | Sequenced Construct Validation (Sanger, AB1 chromatograms, alignment) | new `sequenced-construct-validation` | `workbench.py` with `workflow_tabs` = Sequenced Construct Validation |
| Guides | Cloning Strategy, Genome Integration, CRISPR-Cas Systems | new `guide-cloning-strategy`, `guide-genome-integration`, `guide-crispr-systems` | `scientific_guides.render_*_guide` |

The new routes exist only in desktop mode. In desktop mode the workbench's own Tutorial, FAQ & Comments,
About, Premium & Pricing and Contact tabs are hidden. The workbench's stage navigation inside each workflow stays.

The preview's toolbar is updated to match this table (Verify becomes a single button).

## 9. Tools inside the window

**Engine.** At launch the app starts CloneOne's Streamlit app as a child process:
`python -m streamlit run cloneone/ui/application.py`. It listens on `127.0.0.1` on a free port, headless, with
usage statistics off, the file watcher off and the minimal toolbar. Environment: `CLONEONE_DESKTOP=1`,
`CLONEONE_DESKTOP_TOKEN` (a random secret per launch) and `CLONEONE_LIBRARY_ROOT`. The app polls
`/_stcore/health` until it is ready, restarts the engine once if it exits unexpectedly, and stops it on quit.
Engine output goes to `~/Library/Logs/CloneOne/engine.log`. Starting the engine at launch, not at the first
tool click, keeps the first tool fast.

**Tool pane.** Opening a tool replaces the inspector with the tool pane. The pane has a header (tool name,
the item it started with, a full-width toggle and Close) and a `QWebEngineView` showing
`http://127.0.0.1:<port>/<route>?token=<secret>&item=<item id>`. A splitter lets the user widen the pane. The
full-width toggle hides the item list and viewer while the tool needs the room. Closing the tool brings the
inspector back. One tool is shown at a time. A recently used tool keeps its view, and therefore its Streamlit
session, alive in the background so that returning to it keeps its inputs. How many to keep is left to the
builder (at least the last one).

**Desktop mode in the existing code.** Every change is behind one check, `desktop_mode()` in a new pure-Python
module `cloneone/desktop_bridge.py`. That module needs no Qt, so both processes and the tests can import it.
With the mode off, nothing changes. The touch points:

1. `cloneone/ui/application.py`: register the desktop routes from section 8. Skip the showcase and language
   selector. If the request lacks the right `token`, render only "Open this page from the CloneOne app" and stop.
2. `cloneone/ui/direct_tool_page.py`: skip the sidebar, public header, related tools and the analytics event.
3. `cloneone/ui/upload_controls.limited_file_uploader`: all 18 upload sites go through this function. In desktop
   mode it shows **Choose from library**: a picker of library items whose extensions match the uploader's `type`
   list, searchable by name and folder. It returns the same upload-like object that `project_repository.LocalProjectFile`
   already provides (a single object or a list, as the caller expects). The existing role size limits still apply.
   The picker records the chosen item IDs for provenance (section 10).
4. `cloneone/ui/sequence_input._render_source_controls`: in desktop mode the "Paste sequence / Upload file"
   choice is replaced by the library picker. The item handed in with `item=` is preselected and loaded
   automatically through `set_shared_input`, because opening a tool on a selected item is the user's explicit
   action. Pasting new sequences happens through New sequence in the window.
5. Results (section 10): `st.download_button`, which already passes through the `cloneone/ui/i18n.py` wrapper.

**Look.** In desktop mode a small stylesheet sets the system font, CloneOne's colours and compact spacing so that
tool screens sit comfortably in the window. Controls remain Streamlit controls.

## 10. Results and saving

**Capture.** In desktop mode the wrapped `download_button` keeps its position in the tool screen. Its label
changes from "Download …" to "Save … to library". Pressing it writes the bytes into
`.cloneone/pending/<result id>/` with `manifest.json`: tool ID and title, original file name, MIME type, the item
IDs used as inputs (handed in or picked), creation time and the CloneOne version. Callable `data` is called
first. As a safety net, the Qt side also catches any browser download from the engine through
`QWebEngineProfile.downloadRequested` and stores it the same way, with the tool and handed-in item as inputs.

**Unsaved results.** The window watches `.cloneone/pending/`. Each new result appears under "Unsaved results" in
the sidebar, and the Save sheet opens. Results stay there until saved or discarded, including across restarts.
Quitting with unsaved results asks first.

**Save sheet** (preview screen 3): name (prefilled from the file name), Save in (folder tree, defaulting to the
folder of the first input item), Save as (offered only when CloneOne can convert: GenBank or FASTA for annotated
DNA; anything else keeps its own format), Also keep (links to inputs, on by default), tags and notes. The full
destination path is shown. If the name already exists the sheet asks "Keep both" or "Replace". Saving moves
the file into the folder, records the item in the index, adds links (result made from each input) and a history
entry on the result and on each input, then removes the pending entry. Discard deletes the pending entry after
confirmation.

## 11. The library on disk

- **Root:** `~/Documents/CloneOne Library` by default. It can be changed in Settings to any folder, including
  an external or shared drive. If the chosen folder is synced by iCloud Drive, Settings warns that iCloud can
  move files off the Mac and damage the index, and suggests a local folder instead. On the owner's Mac,
  Documents is not synced by iCloud.
- **Projects** are top-level folders. **Folders** nest inside projects at any depth. New projects start empty;
  the user creates folders such as Vectors, Inserts, Primers, Constructs and Sanger reads.
- **Items** are files with these extensions: `.gb .gbk .genbank .ape .fasta .fa .fas .fna .ffn .faa .pep .embl .dna
  .gp .gpt .ab1 .abi .txt .seq`. They are read with the existing
  `cloneone.services.sequence_io.parse_project_sequence`, so files are read exactly as uploads are. AB1 traces use
  `ab1_tools.parse_ab1_bytes`. Other files (PNG maps, CSV tables, PDF reports) are listed as attachments and open
  in their default Mac app.
- A file holding several records is one item. The viewer shows the first record, the record count and a picker.
- **Names:** an item's name is its file name without the extension, and renaming renames the file. Project and
  folder names follow the reserved-character rules in `project_repository._clean_project_name` but allow up to
  100 characters, because "GFP expression in E. coli" is longer than the old 15-character limit.
- **New sequence** saves DNA and RNA as GenBank, which keeps the topology, and protein as FASTA.
- **Import** copies files into the chosen folder and never moves or changes the originals.
- **Trash** is `Trash/` inside the library. The index remembers the original location for Put back. Empty Trash
  deletes permanently after confirmation.
- **Hidden index folder** `.cloneone/`: `library.sqlite`, `pending/`, `backups/` (a dated copy of the index once
  a day, keeping the last 14) and `lock`.
- **Changes made in Finder** are picked up with `QFileSystemWatcher` plus a rescan when the app becomes active. A
  renamed or moved file with the same content hash keeps its item ID, links and history.
- **Shared drives:** opening a library writes `.cloneone/lock` (user, host, process, time). A second app that finds
  a fresh lock opens the library read-only and says who has it open. A stale lock (process gone, or no heartbeat
  for 2 minutes) is taken over.
- **Old projects:** if `~/CloneOne_projects` exists, the first launch offers to copy its projects into the library.
  It never moves them.

## 12. Library index

SQLite at `.cloneone/library.sqlite`. Files are the source of truth for sequences. The index holds what files
cannot: item ID (UUID), relative path, size, modification time, SHA-256, cached display fields (kind, length,
topology, molecule, description), created time and how the item was made, star, tags, notes, links
(from, to, relation) and history (item, time, text). Search covers names, descriptions, feature labels, tags and
notes. If the index is lost, a rescan rebuilds items and search from the files. Stars, tags, notes, links and
history come back from the latest backup. The schema carries a version number with migrations.

## 13. Viewers

Painted natively with `QPainter`, using the feature coordinates already present in `SequenceDocument.features`.
They compute no new science.

- **Map:** circular for circular topology, linear otherwise. Features are drawn as arrows in their strand
  direction and coloured by type. Labels use leader lines and collision avoidance, as in the preview. The
  feature-type colours are the preview's: CDS orange, promoter green, terminator red, origin grey, marker purple,
  tag teal, repressor blue, sites gold, primers navy. Labels always carry the name, so colour is never the only cue.
- **Sequence:** monospace, 60 per line in blocks of 10 with position numbers. It must stay smooth for the largest
  allowed input (25 MB genome).
- **Features:** sortable table of name, type, start, end, strand and length.
- **History:** the item's history entries, newest last.
- **AB1:** the Trace tab draws the four channels (A green, C blue, G black, T red) with base calls. Base calls
  shows the called sequence. Quality and trimming come from `ab1_tools`.

## 14. Security and privacy

- The engine listens only on `127.0.0.1`. Every desktop page requires the per-launch token. Without it, a page
  shows nothing else.
- Library reads from the engine go only through item IDs resolved by `desktop_bridge` inside the library root.
  Paths that resolve outside the root are refused. URLs never contain sequences or file paths.
- Streamlit XSRF protection stays on. Nothing is sent off the Mac. The public analytics events are off in desktop mode.

## 15. Packaging and dependencies

- New optional extra in `pyproject.toml`: `desktop = ["PySide6==<pinned 6.x supporting Python 3.13>"]`. The
  Addons wheel provides QtWebEngine. Build tools go in a separate `macos-build` extra (PyInstaller). Web
  deployment dependencies do not change.
- Entry point: `cloneone-desktop = "cloneone.desktop.app:main"` (and `python -m cloneone.desktop`).
- `tools/build_macos_app.py` builds `dist/CloneOne.app` with PyInstaller in one-folder mode for arm64. The
  icon is made from `cloneone/assets/cloneone_logo.png`. The app is ad-hoc signed for the owner's Mac.
  Installation copies it to `~/Applications`.
- Qt and PySide6 are LGPLv3, and QtWebEngine includes Chromium components. `THIRD_PARTY_NOTICES.md` gains their
  notices, and the bundle keeps Qt as separate replaceable libraries (one-folder mode). The owner chose an
  owner-only build, so a licence review, Developer ID signing and notarization are needed only before
  sharing the app.
- Downloads needed: PySide6 (about 350 MB installed) and PyInstaller, into CloneOne's `.venv` (Python 3.13.15, arm64).

## 16. Phases and acceptance

1. **Library window.** Projects, folders, import, New sequence, viewers, inspector, stars, tags, notes, Trash,
   smart folders, search, Finder changes, lock, index and backups. Accepted when the preview's example project can
   be built by hand from real files and every action in section 6 works from its one place.
2. **Tools inside the window.** Engine, tool pane, desktop mode touch points, library pickers, result capture,
   Unsaved results and the Save sheet. Accepted when every entry in section 8 opens the right screen with the
   selected item, every upload site offers the library picker, every download becomes a saved item with links and
   history, and the web app with desktop mode off matches today's behaviour.
3. **CloneOne.app.** Bundle, icon, first launch, Settings (library location), old-project copy. Accepted when the
   owner opens the app from Applications, works offline, and quitting leaves no engine process behind.

## 17. Testing

- Pure-Python parts (library store, index, lock, pending results, `desktop_bridge`, desktop-mode switches in the
  Streamlit code) get pytest tests that need no Qt.
- Qt widgets get smoke tests with `pytest-qt` on the offscreen platform.
- Guard tests prove that with `CLONEONE_DESKTOP` unset, routes, sidebars, uploads and download buttons are
  unchanged.
- Scientific services are not modified, so their existing tests stay as they are.
- The owner allows Claude to run pytest during the build: the new desktop tests, plus the existing tests
  covering every changed file. Results are reported as they are, including failures.

## 18. Calls made by Claude for the owner to check

- Each tool step is listed once (section 8). GOI Optimization and both Final Construct Validations appear only as
  steps in their workflows.
- No File or Tools menu in the macOS menu bar, because they would repeat the toolbar.
- In-tool paste and upload are replaced by the library picker, and new sequences are pasted via New sequence.
- A tool opened on a selected item loads that item automatically.
- The engine starts at app launch, not at the first tool click.
- Upload size limits from the web app stay in place.
- Multi-record files stay one item with a record picker.
- Project and folder names up to 100 characters.
- Notes, tags, stars, links and history live in the index, with daily backups.
- Light appearance only, English only, Apple silicon only, for this version.

## 19. Left to the builder

Module layout inside `cloneone/desktop/`, Qt model classes, the exact PySide6 version pin, keyboard shortcuts, how
many tool views to keep alive, label-collision details, the desktop stylesheet for tool screens, and the PyInstaller
spec details.
