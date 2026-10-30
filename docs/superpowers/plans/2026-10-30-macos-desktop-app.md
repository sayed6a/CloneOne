# CloneOne for Mac Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** A macOS app with a Qt library window (folders, items, viewers, inspector) that saves sequences as plain files and runs CloneOne's existing Streamlit tools inside the window.

**Architecture:** Pure-Python library layer (`cloneone/desktop/*` without Qt: names, index, store, reader, lock, backups, map geometry, engine manager, tool catalogue) under a PySide6 window. CloneOne's Streamlit app runs as a child "engine" on 127.0.0.1. A desktop mode, switched on only by `CLONEONE_DESKTOP=1` and implemented in `cloneone/desktop_bridge.py`, removes the duplicated chrome, replaces uploads with library pickers and turns downloads into pending library results.

**Tech Stack:** Python 3.13.15 (`.venv`, arm64), PySide6 6.11.3 (Widgets + WebEngine), SQLite (stdlib), Biopython/sgffp via existing parsers, Streamlit 1.62.0, pytest 8 + pytest-qt 4.5.0, PyInstaller 6.22.3.

**Spec:** `docs/superpowers/specs/2026-10-30-macos-desktop-app-design.md` (approved 30 Oct 2026). Approved preview: https://claude.ai/artifact/3Z2dFAZ74BzvKaEF1CTp36

## Global Constraints

- Branch `feature/macos-desktop`. Commit after every task in the repository's style (one imperative sentence, body optional), ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Run tests from the repository root with `.venv/bin/python -m pytest …`. The owner allows running them. Report failures as they are.
- Desktop mode only when `CLONEONE_DESKTOP=1`. With it unset, every route, sidebar, upload and download button behaves exactly as on `develop`.
- No scientific service, parser or validation rule changes. Existing scientific tests are not edited.
- No option repeats within a screen. The spec §6 table is the single source of where each action lives.
- Library root default `~/Documents/CloneOne Library`. Hidden folder `.cloneone/` holds `library.sqlite`, `pending/`, `backups/` (keep 14, one per day) and `lock` (stale after 120 s). Trash is `Trash/` in the root.
- Item extensions: `.gb .gbk .genbank .ape .fasta .fa .fas .fna .ffn .faa .pep .embl .dna .gp .gpt .ab1 .abi .txt .seq`. Any other visible file is an attachment.
- Largest readable item: 25 MiB (`cloneone.deployment.GENOME_FILE_LIMIT_BYTES`). Upload role limits stay in force in tool pickers.
- Names: 1–100 characters; reject `< > : " / \ | ?` `*`, control characters, a leading `.` and a trailing `.` or space.
- Engine: `127.0.0.1`, free port, env `CLONEONE_DESKTOP=1`, `CLONEONE_DESKTOP_TOKEN`, `CLONEONE_LIBRARY_ROOT`. Log `~/Library/Logs/CloneOne/engine.log`.
- Never delete, overwrite or move a user file without an explicit user choice. "Replace" moves the old file to Trash.
- Feature colours: cds `#C76F1A`, promoter `#2E8B57`, terminator `#B83A3A`, origin `#7B8290`, marker `#6A4BB0`, tag `#00807C`, regulator `#3B6FB6`, site `#A07A00`, primer `#073B7C`, region `#C2185B`. Selection `#145DA0`. Brand navy `#073B7C`, teal text `#007C79`. Light appearance only, English only, arm64 only.
- `cloneone/desktop/__init__.py` and every non-Qt module must import without PySide6 installed. The engine imports them.

## Review Focus

1. A file changes in Finder while the app runs (renamed, moved, deleted, or still being written). The library follows it, keeps item IDs for renames and moves, and never crashes. Tests: Task 4.
2. A folder holds unreadable files (corrupt GenBank, zero-byte, binary, larger than 25 MiB). The item is listed with a plain reason and the viewer shows it. Tests: Task 3.
3. The same name already exists, or a name is illegal (import, new, rename, save). The result is "name 2", or a Keep both / Replace choice, or a readable refusal. Tests: Tasks 1, 4, 15.
4. The engine cannot start or dies (port taken, missing package). The tool pane shows the reason, Retry and the log path, and the library stays usable. Tests: Task 14.
5. A large item is opened (25 MiB genome, thousands of features). Parsing runs off the UI thread and the sequence view formats only visible lines. Tests: Task 9.

---

## Phase A: Library window

### Task 1: Dependencies, package skeleton, names and paths

**Files:**
- Modify: `pyproject.toml` (extras, script)
- Create: `cloneone/desktop/__init__.py` (docstring only, no Qt import), `cloneone/desktop/__main__.py`, `cloneone/desktop/names.py`, `cloneone/desktop/paths.py`
- Test: `tests/desktop/conftest.py`, `tests/desktop/test_names.py`, `tests/desktop/test_paths.py`

**Interfaces:**
- Produces: `names.clean_name(value: str) -> str` (raises `ValueError` with a sentence for the user), `names.unique_path(path: Path) -> Path`, `names.MAX_NAME_LENGTH = 100`; `paths.default_library_root() -> Path`, `paths.logs_dir() -> Path`, `paths.support_dir() -> Path`, `paths.is_icloud_synced(path: Path, home: Path | None = None) -> bool`, `paths.DesktopSettings(library_root: Path, offered_old_projects: bool = False)`, `paths.load_settings(path: Path | None = None) -> DesktopSettings`, `paths.save_settings(settings: DesktopSettings, path: Path | None = None) -> None`; fixture `library` (an opened `LibraryStore` on `tmp_path / "Lib"`, available from Task 4) and helper `write_genbank(path, seq, *, topology, features)` in `tests/desktop/conftest.py`. `conftest.py` sets `QT_QPA_PLATFORM=offscreen`.

- [ ] **Step 1: Add the extras and the script, then install them.**
  `pyproject.toml`: `desktop = ["PySide6==6.11.3"]`, `macos-build = ["pyinstaller==6.22.3"]`, append `"pytest-qt==4.5.0"` to `dev`, and `[project.scripts] cloneone-desktop = "cloneone.desktop.app:main"`. Run `.venv/bin/python -m pip install -e ".[dev,desktop,macos-build]"` (network; run outside the sandbox if blocked). Expected: `.venv/bin/python -c "import PySide6.QtWebEngineWidgets"` exits 0.
- [ ] **Step 2: Write the failing tests.**

```python
def test_clean_name_accepts_long_project_names():
    assert clean_name("  GFP expression in E. coli ") == "GFP expression in E. coli"

@pytest.mark.parametrize("bad", ["", "a/b", "x" * 101, ".hidden", "ends.", "tab\tname", "q?"])
def test_clean_name_rejects(bad):
    with pytest.raises(ValueError):
        clean_name(bad)

def test_unique_path_numbers_from_two(tmp_path):
    (tmp_path / "pUC19.gb").write_text("x")
    (tmp_path / "pUC19 2.gb").write_text("x")
    assert unique_path(tmp_path / "pUC19.gb") == tmp_path / "pUC19 3.gb"

def test_default_root_is_documents(monkeypatch, tmp_path):
    monkeypatch.setenv("HOME", str(tmp_path))
    assert default_library_root() == tmp_path / "Documents" / "CloneOne Library"

def test_icloud_detection(tmp_path):
    (tmp_path / "Library/Mobile Documents/com~apple~CloudDocs/Documents").mkdir(parents=True)
    assert is_icloud_synced(tmp_path / "Documents" / "Lib", home=tmp_path)
    assert not is_icloud_synced(tmp_path / "Lab" / "Lib", home=tmp_path)

def test_settings_round_trip(tmp_path):
    s = DesktopSettings(library_root=tmp_path / "L", offered_old_projects=True)
    save_settings(s, tmp_path / "settings.json")
    assert load_settings(tmp_path / "settings.json") == s
```

- [ ] **Step 3: Run them.** `.venv/bin/python -m pytest tests/desktop/test_names.py tests/desktop/test_paths.py -v`. Expected: FAIL (modules missing).
- [ ] **Step 4: Implement `names.py` and `paths.py`.** `is_icloud_synced` is True for paths under `~/Library/Mobile Documents`, and for paths under `~/Documents` or `~/Desktop` when `~/Library/Mobile Documents/com~apple~CloudDocs/Documents` exists. `load_settings` returns defaults when the file is missing or unreadable. `__main__.py` calls `cloneone.desktop.app.main()` (the module arrives in Task 8).
- [ ] **Step 5: Run the tests.** Expected: PASS.
- [ ] **Step 6: Commit.** "Add the desktop package skeleton with name and path rules"

### Task 2: Library index

**Files:**
- Create: `cloneone/desktop/library_index.py`
- Test: `tests/desktop/test_library_index.py`

**Interfaces:**
- Produces: `SCHEMA_VERSION = 1`; frozen dataclasses `ItemRecord(item_id, rel_path, name, kind, size, mtime, sha256, type_label, length: int | None, unit, topology, description, search_text, created_at, created_by, starred: bool, tags: tuple[str, ...], notes, status, error, original_rel_path)`, where `status` is one of `"ok"`, `"error"`, `"too_large"`, `"missing"`, `"trashed"`; `Link(from_id, to_id, relation)`, `HistoryEntry(at, text)`. `class LibraryIndex(root: Path, *, read_only: bool = False)` with `schema_version()`, `upsert_item(record)`, `get(item_id)`, `by_path(rel_path)`, `by_hash(sha256)`, `in_folder(rel_folder)` (direct children, status not trashed or missing), `all_items()`, `delete(item_id)`, `set_star(item_id, starred)`, `set_tags(item_id, tags)`, `set_notes(item_id, notes)`, `add_link(from_id, to_id, relation)`, `links_for(item_id) -> list[Link]` (both directions), `add_history(item_id, text, at=None)`, `history_for(item_id)` (oldest first), `record_opened(item_id, at)`, `recent(since_iso) -> list[ItemRecord]` (opened or modified since), `starred()`, `search(text)` (case-insensitive over name, description, search_text, tags, notes), `close()`. Timestamps are ISO-8601 UTC strings.

- [ ] **Step 1: Write the failing tests.** `test_new_index_creates_schema_v1` (file at `root/.cloneone/library.sqlite`, `schema_version() == 1`); `test_upsert_and_lookup_by_path_and_hash`; `test_in_folder_lists_direct_children_only` (`"P/Vectors"` excludes `"P/Vectors/Old/x.gb"`); `test_links_are_visible_from_both_ends`; `test_history_is_oldest_first`; `test_search_matches_tags_notes_and_feature_labels`; `test_recent_includes_opened_and_modified`; `test_read_only_index_refuses_writes` (`pytest.raises(PermissionError)` on `set_star`).
- [ ] **Step 2: Run them.** `.venv/bin/python -m pytest tests/desktop/test_library_index.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement `LibraryIndex`.** Tables: `meta(key, value)`, `items(...)` with one column per `ItemRecord` field (tags as JSON text), `links(from_id, to_id, relation, UNIQUE(from_id,to_id,relation))`, `history(item_id, at, text)`, `opened(item_id, at)`. Turn on WAL journaling. A read-only index opens with `mode=ro` URI.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Add the SQLite library index for items, links and history"

### Task 3: Reading items

**Files:**
- Create: `cloneone/desktop/item_reader.py`
- Test: `tests/desktop/test_item_reader.py`

**Interfaces:**
- Consumes: `cloneone.services.sequence_io.parse_project_sequence(path, project_name="") -> list[SequenceDocument]`; `ab1_tools.parse_ab1_bytes(raw, name) -> AB1Record`; `cloneone.deployment.GENOME_FILE_LIMIT_BYTES`.
- Produces: `SEQUENCE_EXTENSIONS`, `TRACE_EXTENSIONS` (tuples, from Global Constraints); `item_kind(path: Path) -> str` (`"sequence"`, `"trace"` or `"attachment"`); dataclass `ItemContent(documents: list[SequenceDocument], trace: AB1Record | None, error: str, too_large: bool)`; `read_item(path: Path) -> ItemContent` (never raises for file content); dataclass `ItemSummary(type_label, length: int | None, unit, topology, description, search_text)`; `summarize(path: Path, content: ItemContent) -> ItemSummary`.

- [ ] **Step 1: Write the failing tests.**

```python
def test_circular_genbank_summary(tmp_path):
    p = write_genbank(tmp_path / "pX.gb", "ATGC" * 500, topology="circular",
                      features=[("CDS", 10, 400, 1, "KanR")])
    s = summarize(p, read_item(p))
    assert (s.type_label, s.length, s.unit, s.topology) == ("Circular DNA", 2000, "bp", "circular")
    assert "KanR" in s.search_text

def test_short_linear_dna_is_an_oligo(tmp_path):
    p = tmp_path / "F.fasta"; p.write_text(">F\nCCGCATATGGTGAGCAAGGGCGAGGAG\n")
    s = summarize(p, read_item(p))
    assert (s.type_label, s.length, s.unit) == ("Oligo", 27, "nt")

def test_protein_fasta(tmp_path):  # unit "aa", type_label "Protein"
def test_multi_record_reports_count(tmp_path):  # description ends with "· 3 records"
def test_read_item_reports_parser_error(tmp_path):  # garbage .gb -> error != "", documents == []
def test_zero_byte_file_is_an_error(tmp_path):
def test_read_item_refuses_files_over_25_mib(tmp_path):  # f.truncate(25*2**20 + 1); too_large is True, nothing parsed
def test_trace_uses_ab1_parser(monkeypatch, tmp_path):  # monkeypatch ab1_tools.parse_ab1_bytes; type_label "Sanger read", unit "bases"
def test_png_is_attachment(tmp_path):  # item_kind == "attachment", type_label "Image"
```

- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.** Type labels: `"Circular DNA"`, `"Linear DNA"`, `"Oligo"` (linear DNA of 80 nt or fewer, unit `"nt"`), `"RNA"` (unit `"nt"`), `"Protein"` (unit `"aa"`), `"Sanger read"` (unit `"bases"`), and for attachments `"Image"`, `"Table"`, `"PDF"` or `"File"` by extension. `search_text` joins feature labels and types. Errors are one sentence and include the parser's message.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Read library items through CloneOne's existing parsers"

### Task 4: Library store (folders, items, Finder changes)

**Files:**
- Create: `cloneone/desktop/library_store.py`
- Test: `tests/desktop/test_library_store.py`

**Interfaces:**
- Consumes: Tasks 1–3; `cloneone.services.sequence_io.parse_pasted_sequences(text, name=...)`; `sequence_utils.make_genbank(sequence, name, topology, features=None)` for new DNA/RNA.
- Produces: frozen dataclasses `FolderNode(name, rel_path, children: tuple[FolderNode, ...], item_count: int, is_project: bool)`, `ScanReport(added, updated, moved, missing)`. `class LibraryStore` with `TRASH_DIR = "Trash"`, attributes `root`, `index`, `read_only`, and methods: `open(root: Path, *, read_only: bool = False) -> LibraryStore` (classmethod; creates root, `.cloneone/`, `Trash/`), `scan(now: str | None = None) -> ScanReport`, `folder_tree() -> FolderNode` (projects are top-level folders except `Trash` and hidden ones), `items_in(rel_folder) -> list[ItemRecord]`, `create_project(name) -> str`, `create_folder(parent_rel, name) -> str`, `import_files(paths, dest_rel) -> list[ItemRecord]`, `new_sequence(dest_rel, name, text, *, topology="linear") -> ItemRecord`, `rename_item(item_id, new_name) -> ItemRecord`, `move_items(item_ids, dest_rel) -> list[ItemRecord]`, `duplicate_item(item_id) -> ItemRecord`, `trash_items(item_ids) -> None`, `put_back(item_ids) -> list[ItemRecord]`, `empty_trash() -> int`, `trashed() -> list[ItemRecord]`, `recent(now: datetime) -> list[ItemRecord]` (7 days), `starred()`, `search(text)`, `path_of(item_id) -> Path`. Every mutation on a read-only store raises `PermissionError`.

- [ ] **Step 1: Write the failing tests.** `test_import_copies_and_never_moves` (the source still exists and is byte-identical); `test_import_same_name_twice_keeps_both` (names `pUC19`, `pUC19 2`); `test_new_dna_sequence_saves_genbank_with_topology` (`.gb`, topology circular round-trips); `test_new_protein_sequence_saves_fasta`; `test_rename_renames_file_and_keeps_id`; `test_rename_rejects_illegal_name` (`ValueError`, file unchanged); `test_trash_and_put_back_restore_original_folder`; `test_empty_trash_deletes_only_trash`; `test_scan_picks_up_file_added_in_finder`; `test_scan_keeps_id_after_finder_rename`; `test_scan_keeps_id_after_finder_move_to_other_folder`; `test_scan_marks_deleted_file_missing`; `test_scan_lists_corrupt_file_with_error_status`; `test_history_written_for_import_rename_move_trash`; `test_folder_tree_counts_and_skips_hidden_and_trash`; `test_read_only_store_refuses_changes`.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.** `scan` walks the root, skipping `.cloneone`, dot-files and `Trash`. New paths are hashed (SHA-256). A new path whose hash matches a record whose old path is gone is a move or rename and keeps its ID. Changed size or mtime means re-read and re-summarize. A record whose file is gone becomes `missing`. History texts: `"Imported from <file name>"`, `"Created as a new sequence"`, `"Renamed from <old>"`, `"Moved from <old folder>"`, `"Moved to Trash"`, `"Put back to <folder>"`, `"Duplicated from <name>"`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Keep the library in plain folders and follow changes made in Finder"

### Task 5: Library lock and index backups

**Files:**
- Create: `cloneone/desktop/lock.py`, `cloneone/desktop/backups.py`
- Test: `tests/desktop/test_lock.py`, `tests/desktop/test_backups.py`

**Interfaces:**
- Produces: `STALE_AFTER_SECONDS = 120`; dataclass `LockState(read_only: bool, holder: str)`; `class LibraryLock(root: Path)` with `acquire(now: float | None = None) -> LockState`, `heartbeat(now=None)`, `release()`. `KEEP_BACKUPS = 14`; `backup_index(root: Path, today: date) -> Path | None` (copies via `sqlite3.Connection.backup` to `.cloneone/backups/library-YYYY-MM-DD.sqlite`, only once per day, then prunes to 14); `restore_user_data(root: Path) -> bool` (after a rebuild, copies stars, tags, notes, links and history from the newest backup, matching by `rel_path` then `sha256`).

- [ ] **Step 1: Write the failing tests.** `test_second_acquire_is_read_only_and_names_holder`; `test_stale_lock_is_taken_over` (heartbeat older than 120 s); `test_lock_of_dead_local_process_is_taken_over`; `test_release_removes_lock`; `test_backup_once_per_day`; `test_backups_pruned_to_14`; `test_restore_user_data_after_index_loss` (star, tag, note and link survive deleting `library.sqlite`, then `scan()` and `restore_user_data`).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement both modules.** The lock file is JSON `{user, host, pid, heartbeat}`, written atomically. The holder text is `"<user> on <host>"`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Protect a shared library with a lock and back up the index daily"

### Task 6: Map geometry and feature colours

**Files:**
- Create: `cloneone/desktop/map_layout.py`
- Test: `tests/desktop/test_map_layout.py`

**Interfaces:**
- Produces: `TYPE_COLOURS: dict[str, str]` (Global Constraints); `colour_key(feature: dict) -> str`; dataclass `FeatureSpan(label, colour_key, start, end, strand, parts: tuple[tuple[int, int], ...])` (0-based, end exclusive, as in `SequenceDocument.features`); `feature_spans(document: SequenceDocument) -> list[FeatureSpan]`; dataclass `CircularFeature(span, segments: tuple[tuple[float, float], ...], label_x, label_y, anchor: str, leader: tuple[float, float, float, float])` (angles are radians clockwise from 12 o'clock, coordinates relative to the centre); `circular_layout(spans, length, *, radius=110.0, label_radius=142.0, min_gap=17.0) -> list[CircularFeature]`; dataclass `LinearFeature(span, lane: int, x0: float, x1: float, label_right_aligned: bool)` (fractions 0–1); `linear_layout(spans, length, *, width_px: float, char_px: float = 7.0) -> list[LinearFeature]`.

- [ ] **Step 1: Write the failing tests.**

```python
def test_quarter_arc():
    (f,) = circular_layout([span(0, 1000)], 4000)
    assert f.segments == ((0.0, pytest.approx(math.pi / 2)),)

def test_origin_spanning_feature_has_two_segments():
    (f,) = circular_layout([span(3900, 100, parts=((3900, 4000), (0, 100)))], 4000)
    assert len(f.segments) == 2

def test_labels_keep_min_gap_per_side():
    fs = circular_layout([span(i * 20, i * 20 + 10) for i in range(6)], 6000)
    ys = sorted(f.label_y for f in fs if f.anchor == "start")
    assert all(b - a >= 17.0 - 1e-6 for a, b in zip(ys, ys[1:]))

def test_colour_keys():
    assert colour_key({"type": "CDS", "label": "KanR"}) == "marker"
    assert colour_key({"type": "CDS", "label": "lacI"}) == "regulator"
    assert colour_key({"type": "CDS", "label": "EGFP"}) == "cds"
    assert colour_key({"type": "rep_origin", "label": "ori"}) == "origin"
    assert colour_key({"type": "primer_bind", "label": "T7"}) == "primer"
    assert colour_key({"type": "misc_feature", "label": "MCS"}) == "site"

def test_linear_lanes_do_not_overlap_labels():  # EGFP CDS case from the preview: 2 lanes
```

- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.** The label layout is the preview's: right side when sin ≥ 0, sorted by ideal y, pushed down to keep `min_gap`, x = ±max(|sin|·label_radius, √(150² − y²)). Colour keywords (case-insensitive on label, gene or product): marker = `AmpR KanR CmR TetR SmR SpecR Hyg Neo Puro Bla Zeocin resistance`; regulator = `lacI lacIq tetR araC repressor`; tag = `His 6xHis FLAG Myc HA GST MBP Strep tag` or type `sig_peptide`; site = type `misc_feature` with `MCS` or `cloning site`, or type `restriction_site`. Otherwise by type: `CDS`/`gene` → cds, `promoter` → promoter, `terminator` → terminator, `rep_origin`/`origin` → origin, `primer_bind` → primer, anything else → region.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Lay out circular and linear maps with the preview's colours"

### Task 7: Sequence formatting

**Files:**
- Create: `cloneone/desktop/sequence_format.py`
- Test: `tests/desktop/test_sequence_format.py`

**Interfaces:**
- Produces: `line_count(length: int, per_line: int = 60) -> int`; `format_sequence_lines(sequence: str, first_line: int, count: int, *, per_line: int = 60, block: int = 10) -> list[str]`, where each line is `f"{position:>9}  "` followed by the blocks joined by single spaces, and position is 1-based.

- [ ] **Step 1: Write the failing tests.** `test_first_line_format` (`"        1  ATGGTGAGCA AGGGCGAGGA …"`); `test_last_partial_line`; `test_only_requested_lines_are_formatted` (a 25 MiB string; `format_sequence_lines(s, 1000, 40)` returns 40 lines in under 50 ms).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it** by slicing only `[first_line*per_line, (first_line+count)*per_line)`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Format only the visible lines of long sequences"

### Task 8: Main window, toolbar, sidebar and item list

**Files:**
- Create: `cloneone/desktop/app.py`, `cloneone/desktop/main_window.py`, `cloneone/desktop/sidebar.py`, `cloneone/desktop/item_list.py`, `cloneone/desktop/tool_catalog.py`, `cloneone/desktop/theme.py`
- Test: `tests/desktop/test_tool_catalog.py`, `tests/desktop/test_main_window.py`

**Interfaces:**
- Consumes: `LibraryStore` (Task 4), `LibraryLock` (Task 5).
- Produces: `tool_catalog.ToolEntry(key, label, route, handler)` and `ToolGroup(key, label, entries)`; `TOOL_GROUPS` exactly as in spec §8, with group labels `Sequence, Primers, Digest, Plasmids, Cloning, CRISPR, Eukaryotic, Verify, Guides`. A group with one entry opens it directly. `DESKTOP_ONLY_ROUTES = ("cds-expression-cloning", "sequenced-construct-validation", "guide-cloning-strategy", "guide-genome-integration", "guide-crispr-systems")`; `entry_for_route(route) -> ToolEntry`. `app.main(argv: list[str] | None = None) -> int` (Task 17 adds `--engine`). `MainWindow(store, *, lock_state, engine=None)` with `toolbar_actions: dict[str, QAction]` keyed `import, new_sequence, new_folder` plus group keys, `sidebar: SidebarView` (signal `selectionChanged(str)` carrying a folder `rel_path` or `"smart:recent"`, `"smart:starred"`, `"smart:trash"` or `"pending:<id>"`), `item_list: ItemListView` (signal `itemSelected(str)`), `status_text() -> str`. `theme.COLOURS` and `theme.stylesheet() -> str` hold the preview colours.

- [ ] **Step 1: Write the failing tests.**

```python
def test_catalogue_lists_each_tool_once():
    routes = [e.route for g in TOOL_GROUPS for e in g.entries]
    assert len(routes) == len(set(routes)) == 18
    assert "codon-optimization" not in routes and "rna-final-construct-validation" not in routes

def test_toolbar_has_exactly_the_spec_actions(qtbot, library):
    w = MainWindow(library, lock_state=LockState(False, "")); qtbot.addWidget(w)
    labels = [a.text() for a in w.toolbar.actions() if a.text()]
    assert labels == ["Import", "New sequence", "New folder", "Sequence", "Primers", "Digest",
                      "Plasmids", "Cloning", "CRISPR", "Eukaryotic", "Verify", "Guides"]

def test_no_visible_action_label_repeats(qtbot, library):  # across toolbar, sidebar footer and inspector buttons
def test_selecting_folder_lists_its_items(qtbot, library):
def test_menu_bar_has_only_standard_menus(qtbot, library):  # ["CloneOne", "Edit", "Window", "Help"] (Qt merges the app menu on macOS; assert by objectName)
def test_read_only_library_shows_banner_and_disables_changes(qtbot, library):
```

- [ ] **Step 2: Run them.** `QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest tests/desktop/test_tool_catalog.py tests/desktop/test_main_window.py -v`. Expected: FAIL.
- [ ] **Step 3: Implement it.** Layout as spec §7: QSplitter [sidebar | (item list over viewer) | inspector]. The item table has a clickable star column and sortable columns. Its right-click menu holds Rename, Duplicate and Move to Trash. The sidebar footer holds New project. Trash view adds Put back and Empty Trash above the list. Group buttons with menus use `QToolButton.InstantPopup`. Tool actions emit `toolRequested(ToolEntry)`, which Phase B connects. The toolbar search field filters the list through `store.search(text)` across the whole library while it has text, and clearing it returns to the selected folder. Add `test_search_field_lists_matches_from_all_folders`. `app.main` loads settings, opens the store, acquires the lock, runs `scan()` and `backup_index()`, then shows the window. Fixed window colours come from `theme`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Add the Qt library window with one place for every action"

### Task 9: Viewers

**Files:**
- Create: `cloneone/desktop/viewer.py`, `cloneone/desktop/map_view.py`, `cloneone/desktop/sequence_view.py`, `cloneone/desktop/trace_view.py`, `cloneone/desktop/worker.py`
- Test: `tests/desktop/test_viewer.py`

**Interfaces:**
- Consumes: `read_item` (Task 3), `map_layout` (Task 6), `sequence_format` (Task 7), `LibraryIndex.history_for`.
- Produces: `worker.run_in_background(fn, on_done, on_error) -> None` (QThreadPool; callbacks on the UI thread). `ViewerTabs(store)` with `show_item(item_id) -> None`, `tab_labels() -> list[str]` (`["Map", "Sequence", "Features", "History"]`, or `["Trace", "Base calls", "Features", "History"]` for traces), and a record picker shown only when an item has more than one record. `MapView.set_document(doc)`, `SequenceView.set_sequence(text)` (paints visible lines only), `TraceView.set_trace(record)`.

- [ ] **Step 1: Write the failing tests.** `test_tabs_for_dna_and_trace`; `test_map_paints_circular_and_linear_offscreen` (`grab()` returns a non-null image); `test_error_item_shows_reason` (corrupt file → the Map tab shows the reader's sentence); `test_reading_happens_off_the_ui_thread` (`show_item` returns before a slow monkeypatched `read_item` finishes; `qtbot.waitUntil` sees the content); `test_record_picker_only_for_multi_record`; `test_features_table_shows_one_based_coordinates` (feature start 0 → shown 1).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.** Maps follow the preview: ring radius 110, band 14 px, arrow heads 9 px, leader lines in `#8D939C`, name and length in the centre. AB1 channel colours: A `#1B7A34`, C `#1F5FBF`, G `#1D1D1F`, T `#C62828`. Show `AB1Record.warnings` above the trace. `show_item` calls `index.record_opened(item_id, now)` so that Recent includes opened items. An attachment shows its file type and an Open button that uses its default Mac app (`QDesktopServices.openUrl`). Add `test_show_item_records_opened` and `test_attachment_offers_open_in_default_app`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Show maps, sequences, features, history and traces for library items"

### Task 10: Inspector, dialogs, drag and drop, and Finder watching

**Files:**
- Create: `cloneone/desktop/inspector.py`, `cloneone/desktop/dialogs.py`, `cloneone/desktop/library_watcher.py`
- Modify: `cloneone/desktop/main_window.py`
- Test: `tests/desktop/test_inspector_dialogs.py`

**Interfaces:**
- Produces: `Inspector(store)` with `show_item(item_id)`, `show_folder(key)` and buttons Show in Finder (`open -R <path>`) and Export… (save a copy via QFileDialog); editable tags and notes, saved through the index. `NewProjectDialog`, `NewFolderDialog`, `NewSequenceDialog` (name, folder, topology for DNA, paste box), each with `values()`. `LibraryWatcher(store)` (QFileSystemWatcher on all folders plus a rescan on `applicationStateChanged` to active), with signal `changed()`.

- [ ] **Step 1: Write the failing tests.** `test_new_sequence_dialog_creates_item_in_selected_folder`; `test_illegal_name_shows_message_and_keeps_dialog_open`; `test_drop_files_on_folder_imports_copies`; `test_notes_and_tags_persist_after_reopen`; `test_finder_rename_updates_list` (rename on disk, then emit `changed`; the same item ID now shows the new name); `test_empty_trash_asks_first` (the confirmation is cancelled and the file remains).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement and wire into `MainWindow`.** Every dialog is a sheet (`Qt.Sheet`, window-modal). An empty folder shows the preview's dashed drop area ("Drag GenBank, FASTA, SnapGene (.dna), EMBL or AB1 files here, or choose Import."), and Trash shows "Trash is empty". Add `test_empty_folder_shows_drop_area`.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Phase A check.** Run `.venv/bin/python -m cloneone.desktop` with a temporary library. Build the preview project by hand from `../Archive_old_versions/test data/plasmids/*.dna`, `goi fasta/*.fa` and the owner's AB1 files. Check every row of spec §6. Note the result in the commit body.
- [ ] **Step 6: Commit.** "Add the inspector, sheets, drag and drop, and live Finder updates"

---

## Phase B: Tools inside the window

### Task 11: Desktop bridge (shared by window and engine)

**Files:**
- Create: `cloneone/desktop_bridge.py`
- Test: `tests/desktop/test_desktop_bridge.py`

**Interfaces:**
- Consumes: `LibraryIndex` (read-only), `project_repository.LocalProjectFile`.
- Produces: `ENV_DESKTOP = "CLONEONE_DESKTOP"`, `ENV_TOKEN = "CLONEONE_DESKTOP_TOKEN"`, `ENV_ROOT = "CLONEONE_LIBRARY_ROOT"`; `desktop_mode(environ=os.environ) -> bool`; `check_token(query_token: str | None, session_state, environ=os.environ) -> bool` (constant-time compare, remembered in `session_state["cloneone_desktop_token_ok"]`); `library_root(environ=os.environ) -> Path`; dataclass `PickerItem(item_id, label, extension)` (label `"pUC19 — GFP expression in E. coli › Vectors"`); `picker_items(extensions: Sequence[str] | None, environ=os.environ) -> list[PickerItem]`; `open_library_item(item_id, environ=os.environ) -> LocalProjectFile` (raises `PermissionError` when the resolved path is outside the root, `FileNotFoundError` when missing); `set_current_route(session_state, route)`; `note_inputs(session_state, item_ids)` and `inputs_for(session_state) -> list[str]` (per current route); dataclass `PendingResult(result_id, directory, file_name, mime, tool_route, tool_title, input_ids, created_at, cloneone_version)`; `write_pending_result(*, data: bytes, file_name, mime, tool_route, tool_title, input_ids, environ=os.environ, now=None) -> PendingResult`; `list_pending(root) -> list[PendingResult]`; `discard_pending(result) -> None`.

- [ ] **Step 1: Write the failing tests.** `test_desktop_mode_only_with_env`; `test_token_check_constant_time_and_remembered`; `test_picker_filters_by_extension_and_skips_trash`; `test_open_library_item_refuses_paths_outside_root` (a crafted index row with `rel_path="../../etc/hosts"` raises `PermissionError`); `test_pending_result_manifest_round_trip`; `test_bridge_imports_without_pyside` (a subprocess with `PySide6` blocked via `sys.modules["PySide6"] = None` imports `cloneone.desktop_bridge`).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.** The manifest is `manifest.json` beside the file, written last so a half-written result is never listed.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Add the desktop bridge for library access and pending results"

### Task 12: Desktop mode in the Streamlit app (routes and chrome)

**Files:**
- Modify: `cloneone/ui/application.py`, `cloneone/ui/direct_tool_page.py`, `cloneone/ui/workbench.py` (the `_workflow_nav` area, lines 288–309, and the tab list, lines 145–155)
- Create: `cloneone/ui/desktop_style.py`, `tests/desktop_engine_app.py` (a test entry that imports `application.py` with env set)
- Test: `tests/desktop/test_streamlit_desktop_mode.py`, `tests/desktop/test_web_unchanged.py`

**Interfaces:**
- Consumes: `desktop_bridge.desktop_mode`, `check_token`, `set_current_route`; `tool_catalog.TOOL_GROUPS`, `DESKTOP_ONLY_ROUTES`.
- Produces: in desktop mode, `application.py` registers a page per catalogue route. `cds-expression-cloning` and `sequenced-construct-validation` run `workbench.py` with `init_globals={"CLONEONE_EMBEDDED_SHELL": True, "CLONEONE_DESKTOP_WORKFLOW": "cds" | "verify"}`, and the guide routes call `scientific_guides.render_cloning_strategy_guide`, `render_genome_integration_guide` and `render_crispr_system_guide`. It skips `render_showcase`, `render_language_selector` and `record_application_session` (no analytics in desktop mode), applies `desktop_style.render_desktop_style()`, and without a valid token renders only `"Open this page from the CloneOne app."`. `render_direct_tool_page` skips the sidebar, `_render_public_context`, `_render_related_tools` and `record_public_tool_event`. The workbench in desktop mode shows only the CDS stages (`cds`) or no stage nav (`verify`), in the main area, and hides the Tutorial, FAQ & Comments, About, Premium & Pricing and Contact tabs.

- [ ] **Step 1: Write the failing tests** (AppTest; env via `monkeypatch.setenv` before `AppTest.from_file`; token via `at.query_params`). `test_web_routes_and_sidebar_unchanged_without_env` (route list equals `public_tools()` slugs plus home and basic-tools; the direct page sidebar still shows "Back to Home"); `test_desktop_without_token_shows_only_notice`; `test_desktop_tool_page_has_no_sidebar_or_related_tools`; `test_desktop_cds_route_shows_only_cds_stages` (button labels equal the five CDS stages; no "Tutorial" or "Premium & Pricing"); `test_desktop_verify_route_opens_sequenced_construct_validation`; `test_guide_routes_render`.
- [ ] **Step 2: Run them.** `.venv/bin/python -m pytest tests/desktop/test_streamlit_desktop_mode.py tests/desktop/test_web_unchanged.py -v`. Expected: FAIL (desktop cases) and PASS (web guard).
- [ ] **Step 3: Implement it.** Every branch is `if desktop_mode():`. The web path stays line-for-line the same. `desktop_style` sets the font stack `-apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif`, the brand colours, compact padding, and hides Streamlit's header and sidebar toggle.
- [ ] **Step 4: Run these tests plus the existing UI suites.** `.venv/bin/python -m pytest tests/desktop tests/test_stage5_public_ui_v2141.py tests/test_plasmid_tool_naming_v2185.py tests/test_stage7_parts_design_v2143.py -v`. Expected: PASS.
- [ ] **Step 5: Commit.** "Run CloneOne tools as single desktop pages without duplicated chrome"

### Task 13: Library pickers and results in the Streamlit app

**Files:**
- Modify: `cloneone/ui/upload_controls.py` (`limited_file_uploader`), `cloneone/ui/sequence_input.py` (`_render_source_controls`, `render_shared_sequence_input` preload), `cloneone/ui/i18n.py` (`_UI.__getattr__` for `download_button`)
- Test: `tests/desktop/test_streamlit_pickers_results.py`

**Interfaces:**
- Consumes: `desktop_bridge.picker_items`, `open_library_item`, `note_inputs`, `inputs_for`, `write_pending_result`; the `item` query parameter.
- Produces: in desktop mode `limited_file_uploader(...)` renders "Choose from library" (a selectbox, multiselect when `accept_multiple_files`) over `picker_items(type)`. It returns `LocalProjectFile` or a list of them, enforces `upload_role_limit(role)` per file, and calls `note_inputs`. `_render_source_controls` shows only the picker (no category, paste or upload radio, no session caption). The handed-in `item` is preselected and loaded once through `set_shared_input(..., source_label="Library item")`. `st.download_button(label, data, file_name=..., mime=..., key=...)` becomes a button labelled with a leading "Download" replaced by "Save" and " to library" appended (for example, "Download GenBank" becomes "Save GenBank to library"). Pressing it calls `write_pending_result` (callable `data` is called first; `str` is UTF-8 encoded) and shows `st.toast("Saved to Unsaved results")`.

- [ ] **Step 1: Write the failing tests.** `test_web_uploader_unchanged_without_env`; `test_picker_returns_local_project_file_and_notes_input`; `test_picker_enforces_role_limit` (a 2 MiB file for role `"insert"` shows the role error and returns None); `test_handed_item_is_preloaded_once`; `test_shared_input_has_no_paste_or_upload_in_desktop`; `test_download_button_relabelled_and_writes_pending_with_inputs`; `test_web_download_button_unchanged_without_env`.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.**
- [ ] **Step 4: Run these tests plus the existing upload, primer and plasmid suites.** `.venv/bin/python -m pytest tests/desktop tests/test_pasted_sequence_fasta_revision_v2194.py tests/test_plasmid_mapper_export_v2193.py -v`. Expected: PASS.
- [ ] **Step 5: Commit.** "Feed tools from the library and send their files to Unsaved results"

### Task 14: Engine process manager

**Files:**
- Create: `cloneone/desktop/engine.py`, `cloneone/desktop/engine_entry.py`
- Test: `tests/desktop/test_engine.py`

**Interfaces:**
- Produces: `class EngineError(RuntimeError)`; dataclass `EngineConfig(library_root: Path, token: str, log_path: Path, python: str = sys.executable, frozen: bool = False)`; `free_port() -> int`; `engine_command(config, port) -> list[str]` (`[python, "-m", "streamlit", "run", <path of cloneone/ui/application.py>, "--server.address", "127.0.0.1", "--server.port", str(port), "--server.headless", "true", "--browser.gatherUsageStats", "false", "--server.fileWatcherType", "none", "--client.toolbarMode", "minimal", "--global.developmentMode", "false"]`; when `frozen`: `[sys.executable, "--engine", <same flags after "run <path>">]`); `engine_env(config, base: Mapping[str, str]) -> dict[str, str]`; `class EngineProcess(config)` with `start() -> int`, `wait_ready(timeout: float = 60.0) -> None` (polls `http://127.0.0.1:<port>/_stcore/health`; raises `EngineError` naming the log path if the process exits or times out), `url_for(route: str, item_id: str | None = None) -> str` (`…/<route>?token=<token>&item=<id>`), `is_running() -> bool`, `ensure_running() -> None` (restarts once per launch), `stop(timeout: float = 5.0) -> None` (terminate, then kill). `engine_entry.run_engine(args: list[str]) -> int` runs `streamlit run <application.py> *args`.

- [ ] **Step 1: Write the failing tests.** `test_command_binds_localhost_and_disables_stats`; `test_env_sets_desktop_token_and_root`; `test_frozen_command_uses_engine_flag`; `test_url_has_token_and_item_but_no_path`; `test_wait_ready_raises_with_log_path_when_engine_exits` (`python=` a script that exits 1); `test_start_stop_real_engine` (marked `slow`: starts the real engine on a temporary library, asserts health 200, then stops and asserts the process is gone).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it** with `subprocess.Popen` (stdout and stderr appended to the log, `start_new_session=True`). Health checks use `urllib.request` to localhost http, which has no TLS so the certificate problem does not apply.
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Start, check and stop the local tool engine"

### Task 15: Tool pane, Unsaved results and the Save sheet

**Files:**
- Create: `cloneone/desktop/tool_pane.py`, `cloneone/desktop/pending_watcher.py`, `cloneone/desktop/save_sheet.py`
- Modify: `cloneone/desktop/library_store.py` (add `save_pending_result`), `cloneone/desktop/main_window.py`, `cloneone/desktop/sidebar.py`, `cloneone/desktop/app.py` (start the engine at launch, stop it on quit)
- Test: `tests/desktop/test_save_results.py`, `tests/desktop/test_tool_pane.py`

**Interfaces:**
- Consumes: `EngineProcess` (Task 14), `PendingResult`, `list_pending`, `discard_pending`, `write_pending_result` (Task 11), `ToolEntry` (Task 8).
- Produces: `LibraryStore.save_pending_result(result: PendingResult, dest_rel: str, name: str, *, collision: str = "ask", tags: Sequence[str] = (), notes: str = "", link_inputs: bool = True) -> ItemRecord`. `collision` is `"ask"` (raises `FileExistsError`), `"keep_both"` (`unique_path`) or `"replace"` (old file to Trash, then save). It records a `"made from"` link per input, history `"Made by <tool title>"` on the result and `"Used by <tool title> to make <name>"` on each input, and removes the pending entry. `ToolPane(engine)` provides `open_tool(entry: ToolEntry, item_id: str | None)`, `close_tool()`, signals `closed()` and `fullWidthToggled(bool)`, keeps the last two tool views alive, and shows the failure state (message, Retry, log path). `PendingWatcher(root)` signals `resultAdded(PendingResult)`. `SaveResultSheet(store, result)` gives name, folder tree (default: first input's folder), format choice (GenBank or FASTA only for annotated DNA), links checkbox, tags, notes, the destination path, and Keep both / Replace on a clash. A `QWebEngineProfile.downloadRequested` safety net writes downloads via `write_pending_result` with the handed-in item as input.

- [ ] **Step 1: Write the failing tests.** `test_save_creates_item_links_and_history`; `test_save_ask_raises_on_clash`; `test_save_replace_moves_old_file_to_trash`; `test_save_genbank_as_fasta_converts`; `test_pending_survives_restart` (new store on the same root lists it); `test_unsaved_results_section_appears_and_disappears` (qtbot); `test_tool_pane_shows_error_state_with_log_path` (engine stub raising `EngineError`); `test_opening_tool_replaces_inspector_and_close_restores_it`; `test_quit_with_pending_results_asks`.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement and wire.** The tool pane header shows tool name, starting item, a full-width toggle and Close. The splitter's default tool-pane width is 480 px.
- [ ] **Step 4: Run the whole desktop suite.** `QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest tests/desktop -v`. Expected: PASS.
- [ ] **Step 5: Phase B check.** Run `.venv/bin/python -m cloneone.desktop`. Open every catalogue entry on a suitable item. Run Design Primers on an EGFP CDS, save the primers, and confirm links and history. Run CDS Expression Cloning end to end with a `.dna` vector and save the construct. Open Verify with an AB1 read. Note the results in the commit body.
- [ ] **Step 6: Commit.** "Open tools beside the library and save their results with links and history"

---

## Phase C: CloneOne.app

### Task 16: First launch, Settings and old projects

**Files:**
- Create: `cloneone/desktop/settings_dialog.py`, `cloneone/desktop/old_projects.py`
- Modify: `cloneone/desktop/app.py`, `cloneone/desktop/main_window.py` (About and Settings in the app menu)
- Test: `tests/desktop/test_first_launch.py`

**Interfaces:**
- Produces: `old_projects.find_old_projects(home: Path) -> list[Path]` (non-hidden folders in `home/"CloneOne_projects"`); `copy_old_projects(store, projects: Sequence[Path]) -> list[str]` (copies each into a project of the same name, `unique_path` on clash, then `scan()`; originals untouched). `SettingsDialog(settings)`: library location with Change…; shows the iCloud warning when `is_icloud_synced`; a changed location opens or creates the library there and never moves the old one. The first launch creates the default root and offers to copy old projects once (`offered_old_projects`). An empty library shows "Create your first project".

- [ ] **Step 1: Write the failing tests.** `test_find_old_projects_skips_hidden`; `test_copy_old_projects_never_moves`; `test_old_projects_offered_once`; `test_icloud_location_shows_warning`; `test_changing_location_reopens_library_without_moving_files`; `test_empty_library_shows_first_project_prompt`.
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement it.**
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Commit.** "Add first launch, Settings and copying of old CloneOne projects"

### Task 17: Build CloneOne.app

**Files:**
- Create: `packaging/CloneOne.spec`, `tools/build_macos_app.py`
- Modify: `cloneone/desktop/app.py` (`--engine` dispatch to `engine_entry.run_engine`; the engine uses `EngineConfig(frozen=True)` when `sys.frozen`), `THIRD_PARTY_NOTICES.md`, `.gitignore` (`build/`, `dist/`)
- Test: `tests/desktop/test_build_script.py`

**Interfaces:**
- Produces: `build_macos_app.pyinstaller_command(spec: Path, dist: Path, work: Path) -> list[str]`; `make_icns(png: Path, out_dir: Path) -> Path` (`sips` resizes to 16–1024 px, then `iconutil -c icns`); `codesign_command(app: Path) -> list[str]` (`["codesign", "--force", "--deep", "--sign", "-", str(app)]`); `main(argv) -> int` with `--install` copying to `~/Applications/CloneOne.app` after printing the destination (an existing app is moved to Trash first). The spec bundles every module named in `pyproject.toml` `py-modules`, the `cloneone` package with its `data/*.json` and `assets/*.png`, `cloneone/ui/application.py` and `cloneone/ui/workbench.py` as plain files at their package paths (Streamlit runs them by path), `streamlit` data files and metadata, `primer3`, `Bio` and `sgffp`, plus the PySide6 WebEngine hooks. Info.plist: `CFBundleName` "CloneOne", `CFBundleIdentifier` "org.cloneone.desktop", `CFBundleShortVersionString` = `cloneone.__version__`, `NSHighResolutionCapable` true, `LSMinimumSystemVersion` "13.0". Target arch arm64.

- [ ] **Step 1: Write the failing tests.** `test_engine_flag_dispatches_to_streamlit` (monkeypatch `engine_entry.run_engine`; `main(["--engine", "--server.port", "1"])` calls it with the remaining args); `test_pyinstaller_command_uses_spec_and_clean_build`; `test_codesign_is_ad_hoc`; `test_install_moves_existing_app_to_trash_not_delete` (fake home).
- [ ] **Step 2: Run them.** Expected: FAIL.
- [ ] **Step 3: Implement the script, the spec and the notices** (Qt/PySide6 LGPLv3 text pointer, Chromium/QtWebEngine notices, PyInstaller bootloader exception).
- [ ] **Step 4: Run the tests.** Expected: PASS.
- [ ] **Step 5: Build.** `.venv/bin/python tools/build_macos_app.py`. Expected: `dist/CloneOne.app` exists, `codesign --verify dist/CloneOne.app` exits 0, and opening it shows the library window. Opening a tool works, so the engine runs inside the bundle. Quitting leaves no `streamlit` or `--engine` process (`pgrep -f "CloneOne.app"` is empty).
- [ ] **Step 6: Commit.** "Build CloneOne.app with PyInstaller for this Mac"

### Task 18: Documentation, full verification and hand-over

**Files:**
- Modify: `README.md` (a "CloneOne for Mac" section: install, library location, what is saved where), `CHANGELOG.md` ("Unreleased: CloneOne for Mac")
- Test: whole suite

- [ ] **Step 1: Run the full suite.** `QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest -q`. Expected: all pass. Any failure on `develop` too is reported separately, not hidden.
- [ ] **Step 2: Phase C check.** Run `tools/build_macos_app.py --install`. Open CloneOne from `~/Applications` with Wi-Fi off. Build the preview project from real files, run three tools, save results, quit and reopen: everything is there. Note the results in the commit body.
- [ ] **Step 3: Write the README and CHANGELOG sections.**
- [ ] **Step 4: Commit.** "Document CloneOne for Mac"
- [ ] **Step 5: Hand over** with superpowers:finishing-a-development-branch. Ask the owner before merging or pushing (memory: finished work goes to `develop` and `main` only when the owner says so).
