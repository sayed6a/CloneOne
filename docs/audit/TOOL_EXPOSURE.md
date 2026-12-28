# Which tools are public, and why

Measured **22 December 2026**. `tests/test_tool_exposure.py` holds this file to
the two registries it describes, the way `tests/test_validation_status.py`
holds the validation table to the public registry.

M-04 asked for this: the README states that "tools that have not passed their
scientific validation stage remain disabled", which would explain a gap between
the desktop and the web, but nothing recorded whether that was the actual
reason for any particular tool. It was not the reason for most of them.

## The counts, and a correction to how they were stated

The register said "15 web tools against 38 desktop screens" and asked why 23
tools were absent. Both figures were wrong.

- **38** counted `.py` files in `cloneone/desktop/tools/`, nine of which are
  infrastructure — `registry.py`, `screen.py`, `widgets.py`,
  `evidence_panel.py`, `item_picker.py`, `provenance.py`,
  `component_editor.py`, `sequence_track.py`, `__init__.py`. `NATIVE_SCREENS`
  registers **26**. The built Mac app's self-test reports `screens: 26`
  independently.
- The public registry holds **15** tools.
- **14** of the 26 native screens have a public counterpart. Matching them
  needs the **handler**, not the tool id: `codon_optimization` is publicly
  catalogued under the slug `codon-optimization` while the desktop reaches the
  same code by the route `goi-optimization`. Matching by id reports 13 shared
  and misses it, which is what this register's M-03 entry did.
- **12** native screens have no public page.
- **1** public tool, `rna_final_construct_validation`, has no native screen —
  so the gap runs both ways, which nothing recorded before.

So the question is why 12 screens are not public, not why 23 are.

## Every native screen

`public` means a tool in `cloneone/data/public_tools.json`, reachable at
`/tools/<slug>`. Reasons use the vocabulary below and nothing else.

| Route | Public as | Why |
|---|---|---|
| `crispr-guide-finder` | `crispr-guide-finder` | public |
| `dna-translation` | `dna-translation` | public |
| `eukaryotic-cassette-validator` | `eukaryotic-cassette-validator` | public |
| `eukaryotic-sequence-analysis` | `eukaryotic-sequence-analysis` | public |
| `goi-optimization` | `codon-optimization` | public, under a different name |
| `orf-finder` | `orf-finder` | public |
| `plasmid-design` | `plasmid-design` | public |
| `plasmid-map` | `plasmid-map` | public |
| `primer-design` | `primer-design` | public |
| `protein-analysis` | `protein-analysis` | public |
| `protein-targeting` | `protein-targeting` | public |
| `restriction-sites` | `restriction-sites` | public |
| `reverse-complement` | `reverse-complement` | public |
| `rna-expression-cloning` | `rna-expression-cloning` | public |
| `guide-cloning-strategy` | — | `not-a-tool` |
| `guide-crispr-systems` | — | `not-a-tool` |
| `guide-genome-integration` | — | `not-a-tool` |
| `final-construct-annotation` | — | `no-web-counterpart` |
| `gc-calculator` | — | `no-web-counterpart` |
| `lambda-red` | — | `no-web-counterpart` |
| `prokaryotic-expression-analysis` | — | `no-web-counterpart` |
| `rna-analysis` | — | `no-web-counterpart` |
| `sequence-alignment` | — | `no-web-counterpart` |
| `cds-expression-cloning` | — | `not-recorded` |
| `rna-optimization` | — | `not-recorded` |
| `sequenced-construct-validation` | — | `not-recorded` |

## The vocabulary

| Reason | What it means |
|---|---|
| `public` | Catalogued in `public_tools.json` and reachable at `/tools/<slug>`. Its validation state is in `VALIDATION_STATUS.md` §1, which `tests/test_validation_status.py` holds to the same registry. |
| `not-a-tool` | Reference content, not a calculation. The three Scientific Guides are articles with citations; they produce no result to validate and no output to export. They are **not absent from the web** — `cloneone/ui/desktop_pages.py:24-28` renders all three through `cloneone.ui.scientific_guides` — they are simply not tools, so they are not in a tool registry. |
| `no-web-counterpart` | Built for the desktop app and never given a web page. The code says so itself, in a comment above these entries in `cloneone/desktop/tool_catalog.py:359-360`: "Built for the desktop app in the November 2026 slices; these have no counterpart in the web pages." |
| `not-recorded` | **No reason is recorded anywhere, and this document does not invent one.** These three have desktop routes and sit in `DESKTOP_ONLY_ROUTES`, but unlike the six above they carry no explanatory comment, and nothing in the repository says whether they are held back for validation, for scope, or by oversight. An owner decision, not an engineering one. |

## What this shows about the README's policy

The README's sentence — "tools that have not passed their scientific
validation stage remain disabled" — is **not** the explanation for any of the
twelve. Three are not tools. Six have no web page because nobody built one,
which is a scope decision rather than a validation one. Three have no recorded
reason at all. **No screen is absent from the web because it failed
validation.**

That does not make the README wrong; it describes a policy, and a policy can be
true while never having been the binding constraint. But a reader would take it
as the explanation for the gap, and it is not. Either the README should say that
the public catalogue is a curated subset rather than everything that passed, or
the three `not-recorded` tools should be given a reason and the sentence left
to stand.

Two further things a reader should know, neither of them recorded before:

- **The same tool has two names.** The desktop calls it GOI Optimization and
  routes to `goi-optimization`; the public catalogue calls it
  `codon_optimization` at the slug `codon-optimization`, with the display name
  "GOI Optimization Tool". Someone searching the repository for one name finds
  half the story, and any count matching the two registries by id is wrong by
  one — as M-03's was.
- **The gap runs both ways.** `rna_final_construct_validation` is a public tool
  with no native screen, so the desktop app is not a superset of the web. Every
  description of the two interfaces in this register had assumed it was.
