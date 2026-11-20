# CloneOne revision, 2026-11-20

The owner's revision list, arranged so that each batch can be adopted on its
own: the easy, self-contained changes first, then the ones that touch shared
behaviour, then the two that need new science or a new window.

Each batch is one commit, with tests, and the app is rebuilt at the end of a
batch so the owner can use what is finished without waiting for the rest.

## Batch 1 — names, menus and the repeated title (items 9, 10, 13, 2)

1. **Item 9.** Plasmids group: "Illustrate Plasmid/Vector/Multiple CDS" becomes
   **Illustrate**; "Design and Generate Plasmid/Vector" becomes **Design new**
   and is listed first.
2. **Item 10.** Cloning group: "CDS Expression Cloning" becomes **Protein CDS**,
   "RNA Expression Cloning" becomes **RNA CDS**; the "Open …" entry at the head
   of each submenu goes, so a strategy is always chosen.
3. **Item 13.** A tool screen no longer repeats its own name and description —
   the pane header already carries the name — and the selected gene's name is
   not added to the tab.
4. **Item 2.** ORF Finder: the "Send selected ORF to Translate" button goes.

## Batch 2 — what every tool shares (items 6, 8, 4)

5. **Item 6.** Evidence and coordinate notes, and the references under them,
   are collapsed by default in every tool and workflow.
6. **Item 8.** One sequence display, the same size in every tool: fixed
   geometry, 60 bases a line, no stretching when the window is widened.
7. **Item 4.** An item chosen in the middle viewer is taken by the open tool as
   its input and is not offered for choosing again inside the tool.

## Batch 3 — the three panes (items 3, 5)

8. **Item 3.** The repository, viewer and tool panes keep their widths when the
   person switches between them, and never run past the screen.
9. **Item 5.** Permanent, visible bars between the three panes.

## Batch 4 — tool-level changes (items 7, 11, 12, 14, 15)

10. **Item 7.** GOI Optimization: restriction sites to avoid, and the N- and
    C-terminal fusion components, are chosen the way the codon strategy is
    chosen (a drop-down, not a tall list); a start codon can be removed.
11. **Item 11.** RNA gene optimization becomes its own tool in the Sequence
    group, as GOI Optimization already is; RNA CDS then opens on cloning and
    takes the optimized RNA gene as its input.
12. **Item 12.** Protein CDS: the vector and the gene are two tabs,
    **Plasmid/Vector** and **Codon-optimized GOI**, loaded by "Load
    plasmid/vector" and "Load GOI".
13. **Item 14.** After validation the construct is shown without its
    annotations; the export still carries them.
14. **Item 15.** Final Construct Validation keeps the reading view and the
    reading-frame choice only: the frame changes what the codon view reads,
    the separate translated sequence goes, and the explanations go with it.
    The view shows the RBS and the first ATG after it.

## Batch 5 — the reading frame (item 16)

15. **Item 16.** The frame is checked **after** ligation, on the finished
    construct, and nothing is added to it or removed from it. The check reads
    the ribosome binding site, the first ATG after it, the vector's own tags
    and signal peptides (His, GST, pelB, OmpA, periplasmic, membrane, or none),
    the frame each is in, any stop before the gene, and the gene itself against
    the optimized gene that went in. The pre-ligation "Reading frame at the
    junction" step, and its offer to add bases, are removed.

## Batch 6 — the three-window rework (item 1)

16. **Item 1, first part.** The repository lists the sequences and files it
    holds, and a sequence opens from there in its own CloneOne window tab with
    two views: what it is (length, GC) above, and the sequence, its
    translation, its restriction map and its illustration below, each
    downloadable, circular or linear, at 360 or 600 dpi.
17. **Item 1, second part.** The middle window is for analysis only:
    parameters above, results below, one run at a time; changing a parameter
    and running again replaces the results.
18. **Item 1, third part.** In the cloning workflow the results appear only
    once the final construct has been made and run, and the final construct
    view stays editable.
