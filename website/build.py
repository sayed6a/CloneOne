"""Rebuild the static pages with Python 3.10+ and the local CloneOne registry."""

import json
import re
import sys
from html import escape as esc
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE.parent
OUT = HERE / "public"
SITE = "https://cloneone.de"
APP = "https://cloneone.streamlit.app"
GH = "https://github.com/sayed6a/CloneOne"
# Optional, public, permanent download URLs for the exact release only.
# Keep empty while installers are unavailable. Never paste signed or private links.
DOWNLOADS = {"macos": "", "windows": ""}
VIDEO = "https://www.youtube.com/watch?v=l-6n45nHxM8"
CFF = (REPO / "CITATION.cff").read_text(encoding="utf-8")
VERSION = re.search(r"^version: (.+)$", CFF, re.MULTILINE)[1]
TITLE = re.search(r'^title: "(.+)"$', CFF, re.MULTILINE)[1]
TOOLS = {
    t["slug"]: t
    for t in json.loads((REPO / "cloneone/data/public_tools.json").read_text(encoding="utf-8"))
}
SLUGS = {t["id"]: slug for slug, t in TOOLS.items()}
PAGES = []
ICONS = {
    "out": "M5 19 19 5M6 5h13v13",
    "arrow": "M3 12h17m-7-7 7 7-7 7",
    "down": "M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5",
    "moon": "M21 13A9 9 0 0 1 11 3a9 9 0 1 0 10 10Z",
    "sun": "M17 12a5 5 0 1 1-10 0 5 5 0 1 1 10 0M12 2v2m0 16v2M2 12h2m16 0h2M5 5l1.5 1.5m11 11L19 19M5 19l1.5-1.5m11-11L19 5",
    "menu": "M3 6h18M3 12h18M3 18h18",
    "close": "M5 5l14 14M5 19 19 5",
    "dna": "M3 3c0 12 18 6 18 18M3 21C3 9 21 15 21 3M5 7h14M4 4h16M5 17h14M4 20h16",
    "map": "M10 3a9 9 0 0 0-7 9m11-9a9 9 0 0 1 7 9M6 18a9 9 0 0 0 14-2M3 9v4l3-2m10-8-3 1 2 3m5 12v-4l-4 1M9 8a5 5 0 1 1-1 7",
    "primer": "M3 5h18M3 19h18M3 10h8l-2-2m12 6h-8l2 2M4 5v5m3-5v5m10 4v5m3-5v5",
    "protein": "M5 18C-3 9 22-1 18 8S1 25 7 12 23 9 21 14 8 24 11 15 18 1 11 4 1 15 5 18Z",
    "cut": "M9 7a3 3 0 1 1-6 0 3 3 0 0 1 6 0Zm0 10a3 3 0 1 1-6 0 3 3 0 0 1 6 0ZM8 9l13 11M8 15 21 4",
    "lines": "M3 5h6m4 0h8M3 12h12m4 0h2M3 19h3m4 0h11",
    "play": "M8 5v14l11-7z",
    "check": "M4 12l5 5L20 6",
    "search": "M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0Zm-2 5 6 6",
    "copy": "M9 9h11v12H9zM5 15H3V3h11v2",
}


def icon(key):
    return f'<svg class="icon {key}" aria-hidden="true" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="{ICONS[key]}"/></svg>'


def link(path, label, cls="", glyph=""):
    return f'<a href="{esc(path)}" class="{cls}">{label}{icon(glyph) if glyph else ""}</a>'


def launch(label="Launch CloneOne", url=APP):
    return link(url, label, "btn primary", "out")


def logo():
    return '<a class="brand" href="/"><img src="/assets/cloneone.png" width="142" height="71" alt="CloneOne"></a>'


NAV = [
    ("/molecular-cloning/", "Molecular cloning"),
    ("/protein-expression/", "Protein expression"),
    ("/tools/", "Tools"),
    ("/downloads/", "Downloads"),
    ("/docs/", "Docs"),
    ("/research/", "Research"),
]


def page(path, title, description, content, data=None):
    assert path.endswith("/") and path not in PAGES
    PAGES.append(path)
    canonical = SITE + path
    title = esc(title if "CloneOne" in title else title + " | CloneOne")
    description = esc(description)
    active = next((p for p, _ in NAV if path.startswith(p)), path)
    nav = "".join(
        f'<a href="{p}"' + (' aria-current="page"' if p == active else "") + f">{label}</a>"
        for p, label in NAV
    )
    structured = ""
    if data:
        data.update({"@context": "https://schema.org", "url": canonical})
        structured = (
            '<script type="application/ld+json">'
            + json.dumps(data, ensure_ascii=False).replace("<", r"\u003c")
            + "</script>"
        )
    footer = "".join(
        "<div><strong>" + name + "</strong>" + "".join(link(p, l) for p, l in links) + "</div>"
        for name, links in [
            (
                "Software",
                [
                    ("/tools/", "Scientific tools"),
                    ("/downloads/macos/", "macOS"),
                    ("/downloads/windows/", "Windows"),
                    ("/releases/", "Release history"),
                ],
            ),
            (
                "Resources",
                [
                    ("/docs/", "Documentation"),
                    ("/docs/#tutorial", "YouTube tutorial"),
                    ("/research/", "Methods &amp; validation"),
                    ("/citation/", "Cite CloneOne"),
                ],
            ),
            (
                "Project",
                [(GH, "GitHub"), (GH + "/issues", "Report an issue"), ("/contact/", "Contact")],
            ),
        ]
    )
    html = f'''<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<meta name="description" content="{description}">
<link rel="canonical" href="{canonical}">
<meta property="og:type" content="website">
<meta property="og:site_name" content="CloneOne">
<meta property="og:title" content="{title}">
<meta property="og:description" content="{description}">
<meta property="og:url" content="{canonical}">
<meta property="og:image" content="{SITE}/assets/preview.jpg">
<meta property="og:image:alt" content="CloneOne for molecular cloning and protein expression analysis, with a DNA helix and folded protein">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="{title}">
<meta name="twitter:description" content="{description}">
<meta name="twitter:image" content="{SITE}/assets/preview.jpg">
<link rel="icon" href="/assets/icon.svg" type="image/svg+xml">
<link rel="stylesheet" href="/assets/site.css">
<script src="/assets/site.js"></script>
{structured}
</head>
<body>
<a class="skip" href="#main">Skip to content</a>
<header><div class="wrap bar">
{logo()}
<nav id="nav" aria-label="Main">{nav}</nav>
<div class="actions"><button id="theme" class="round" aria-label="Toggle color theme">{icon("moon")}{icon("sun")}</button>{launch()}
<button id="menu" class="round" aria-expanded="false" aria-label="Navigation menu" aria-controls="nav">{icon("menu")}{icon("close")}</button></div>
</div></header>
<main id="main" lang="{"de" if path == "/impressum/" else "en"}">{content}</main>
<footer><div class="wrap"><div class="footgrid"><div>{logo()}<p>Open-source software for molecular cloning and protein expression analysis.</p></div>{footer}</div>
<div class="base"><span>© 2026 Sayed Abdullah · CloneOne {VERSION}</span>{link("/privacy/", "Privacy policy")}{link("/impressum/", "Impressum")}</div></div></footer>
</body></html>
'''
    folder = OUT / path.strip("/")
    folder.mkdir(exist_ok=True, parents=True)
    (folder / "index.html").write_text(html, encoding="utf-8")


def intro(eyebrow, title, desc, buttons=""):
    return f'<div class="intro"><div class="wrap"><div class="tag">{eyebrow}</div><h1>{title}</h1><p class="lead">{desc}</p>{buttons}</div></div>'


def article(path, title, desc, body, section="CloneOne", buttons=""):
    page(
        "/" + path + "/",
        title,
        desc,
        intro(section, title, esc(desc), buttons) + f'<article class="wrap prose">{body}</article>',
    )


# Short display names and evidence summaries from README.md and VALIDATION_STATUS.md.
# Official names, input/output lists, sources and related links come from the registry.
INFO = {
    "plasmid-design": (
        "Plasmid design",
        "map",
        "Design",
        "Plan a plasmid with a backbone and annotated components.",
        "Guided and manual modes distinguish the propagation host from the final host. The compatibility checks use components supplied by the researcher. Internal tests cover assembly logic. A draft map cannot establish biological function.",
    ),
    "primer-design": (
        "Primer design",
        "primer",
        "Design",
        "Compare primer pairs, binding regions and amplicons.",
        "Primer3 selects oligos and calculates melting temperatures. The interface distinguishes approximate values for ambiguous bases. Specificity checks cover only the template and any local background provided. TaqMan support is limited to strategy review.",
    ),
    "protein-analysis": (
        "Protein sequence analysis",
        "protein",
        "Expression",
        "Review host compatibility, solubility estimates and aggregation profiles.",
        "Reference checks cover residue count, mass and extinction coefficients. GRAVY is cross-checked against a separate table. Theoretical pI has internal tests, and the instability index remains a heuristic. External databases listed here provide context for further review.",
    ),
    "codon-optimization": (
        "Gene optimization",
        "dna",
        "Expression",
        "Review synonymous changes and protein preservation.",
        "The host presets use compact preferred-codon maps. They do not represent full organism-wide frequency tables. Treat the expression assessment as a heuristic and retain the original coding sequence with the change log.",
    ),
    "restriction-sites": (
        "Restriction mapping",
        "cut",
        "Analysis",
        "Explore enzyme sites, circular maps and simulated fragments.",
        "The mapping service uses REBASE enzyme records. Selected sites are compared with published pBR322 and pUC19 maps. The simulated fragments describe sequence coordinates and cannot establish digestion efficiency.",
    ),
    "orf-finder": (
        "ORF finder",
        "lines",
        "Analysis",
        "Compare reading frames, strands and candidate coding regions.",
        "The service evaluates six frames and reports partial candidates separately. Tests compare boundaries with curated GenBank coding regions on pBR322. A candidate open reading frame alone does not demonstrate expression.",
    ),
    "plasmid-map": (
        "Plasmid maps",
        "map",
        "Design",
        "Illustrate features on circular or linear records.",
        "The map retains supported annotations and compound locations. Restriction coordinates have external comparisons. Feature placement and rendering have internal checks, so review the exported annotations against the original record.",
    ),
    "dna-translation": (
        "DNA translation",
        "dna",
        "Analysis",
        "Compare six translations and export the selected frame.",
        "Translation follows the selected NCBI genetic code. Reference tests compare protein sequences with GenBank translations and codons with NCBI tables. Ambiguous bases can leave an amino acid unresolved.",
    ),
    "reverse-complement": (
        "Complement and reverse",
        "primer",
        "Analysis",
        "Transform DNA while keeping IUPAC ambiguity symbols.",
        "Reverse changes the order, complement replaces each nucleotide symbol, and reverse complement does both. Consistency tests check that ambiguous symbols survive across modules.",
    ),
    "crispr-guide-finder": (
        "CRISPR-Cas guide finder",
        "cut",
        "Design",
        "Inspect guide candidates and strand annotations for genetic engineering.",
        "This sequence-based screen reports candidate coordinates. Its rule catalog awaits independent scientific review. Local comparisons have limited coverage and cannot establish editing activity, specificity or safety.",
    ),
    "eukaryotic-sequence-analysis": (
        "CDS and transcripts",
        "lines",
        "Analysis",
        "Distinguish annotated exon models from splice hypotheses.",
        "Imported models and inferred candidates are labelled separately. The tool lists exons in biological order and can display imported processing annotations. Internal tests cover record handling. Inferred models need independent evidence.",
    ),
    "protein-targeting": (
        "Protein targeting",
        "protein",
        "Expression",
        "Review sequence motifs and possible secretion signals.",
        "Motif and hydrophobic-region screens identify candidates for review. SignalP and DeepLoc are included as research references. CloneOne does not run those models here or confirm localization.",
    ),
    "eukaryotic-cassette-validator": (
        "Expression cassettes",
        "map",
        "Expression",
        "Review annotated modules against the intended expression context.",
        "The checker compares coordinate-assigned features with the selected host profile and design intent. Internal tests cover the rules. An unassigned feature may be present even when the report cannot identify it.",
    ),
    "rna-expression-cloning": (
        "RNA expression cloning",
        "dna",
        "Expression",
        "Review transcript orientation, cassette context and annotations.",
        "The workflow distinguishes a supplied transcript from a genomic strand. Reference comparisons cover folding and thermodynamic tables. The surrounding workflow has internal checks, and predicted structure depends on the underlying model.",
    ),
    "rna-final-construct-validation": (
        "RNA construct validation",
        "check",
        "Expression",
        "Inspect RNA boundaries, manual annotations and the final map.",
        "The review uses the imported or transferred record and its annotations. Internal tests cover validation and export. Published folding comparisons apply only to the shared calculation layer and do not verify a finished construct.",
    ),
}
assert set(INFO) == set(TOOLS), "Update INFO to match public_tools.json"


CLONING = ("plasmid-design", "primer-design", "restriction-sites", "plasmid-map")
EXPRESSION = (
    "protein-analysis",
    "protein-targeting",
    "codon-optimization",
    "eukaryotic-cassette-validator",
)


def card(slug):
    name, glyph, group, summary, _ = INFO[slug]
    terms = " ".join(TOOLS[slug]["search_terms"] + [TOOLS[slug]["display_name"]])
    if slug in CLONING:
        terms += " molecular cloning"
    if slug in EXPRESSION:
        terms += " protein expression analysis"
    return f'''<a href="/tools/{slug}/" class="card" data-group="{group}" data-search="{esc(terms)}">
<span class="tile {glyph}">{icon(glyph)}</span>{icon("out")}<h3>{name}</h3><p>{summary}</p></a>'''


def screenshot(slug):
    name = TOOLS[slug]["display_name"]
    return f'<figure><a href="/assets/{slug}.png"><img loading="lazy" src="/assets/{slug}.png" width="1360" height="910" alt="{esc(name)} in the CloneOne web app"></a><figcaption>{esc(name)} {icon("out")}</figcaption></figure>'


def gallery():
    return "".join(map(screenshot, ("restriction-sites", "protein-analysis", "orf-finder")))


def workflow(path, name, summary, glyph):
    return f"""<a class="focus {glyph}" href="/{path}/">
    <span class="tile {glyph}">{icon(glyph)}</span>
    <div><h2>{name}</h2><p>{summary}</p></div>{icon("arrow")}</a>"""


def workflows():
    return f"""<div class="priorities">
    {workflow("molecular-cloning", "Molecular cloning", "Design primers, map restriction sites and check sequencing reads against your construct.", "map")}
    {workflow("protein-expression", "Protein expression analysis", "Review host compatibility, solubility estimates, aggregation profiles and targeting signals.", "protein")}
    </div>"""


page(
    "/",
    "CloneOne | Molecular cloning and protein expression analysis",
    "Explore molecular cloning and protein expression analysis in CloneOne. Design plasmids, verify constructs and assess protein solubility and host compatibility.",
    f"""<section class="hero"><div class="wrap">
<div class="art"><img src="/assets/helix.webp" fetchpriority="high" width="1800" height="1305" alt=""></div>
<div class="pitch">
<a class="version" href="/releases/"><span></span> Version {VERSION} {icon("arrow")}</a>
<h1>Molecular cloning &amp;<br><em>protein expression analysis</em></h1>
<p>Design and verify plasmids. Compare expression hosts and assess protein solubility and aggregation.</p>
<div class="buttons">{launch()}{link("/downloads/", icon("down") + "Download desktop", "btn secondary")}</div>
<div class="note">{icon("check")} Free web app <b>·</b> No sign-up required</div>
</div></div></section>
<section class="wrap paths" aria-label="Research workflows">{workflows()}</section>
<section class="tint"><div class="wrap block"><div class="row"><h2>Inside CloneOne</h2>{link("/tools/", "View all tools", "more", "arrow")}</div>
<div class="shots pair">{screenshot("restriction-sites")}{screenshot("protein-analysis")}</div>
<div class="buttons">{link(VIDEO, "Watch the cloning tutorial", "more", "play")}{link("/docs/#expression", "Read the protein expression guide", "more", "arrow")}</div></div></section>
<section class="wrap block split"><div><div class="tag">Research</div><h2>How reliable is a result?</h2></div>
<div><p>See which outputs have been checked against published data, which rely on internal tests and where expert review is still needed.</p>
{link("/research/", "Explore methods and validation", "more", "arrow")}</div></section>""",
    {
        "@type": "SoftwareApplication",
        "name": "CloneOne",
        "softwareVersion": VERSION,
        "applicationCategory": "ScienceApplication",
        "operatingSystem": "Web browser, macOS, Windows",
    },
)


def tool_collection(slugs):
    return f"""<section class="wrap block"><div class="row"><h2>Related tools</h2>{link("/tools/", "All tools", "more", "arrow")}</div>
    <div class="grid">{"".join(map(card, slugs))}</div></section>"""


page(
    "/molecular-cloning/",
    "Molecular cloning",
    "Explore plasmid design, primer design, restriction mapping and construct verification in CloneOne.",
    intro(
        "CloneOne",
        "Molecular cloning",
        "Review a plasmid design, inspect the annotated map and compare the final construct with sequencing reads.",
        launch("Open plasmid design", APP + "/plasmid-design"),
    )
    + f"""<section class="wrap block split overview">
    <div><h2>From design to verification</h2>
    <p>For a single analysis, open a tool such as restriction mapping. For a connected project, open {link(APP, "CloneOne")} and choose <strong>Tools → Cloning Workflow</strong>. The CDS and RNA workspaces keep the design and its annotations together.</p>
    <p><strong>Final Construct Validation</strong> reviews the proposed sequence and its features. <strong>Sequenced Construct Validation</strong> compares the expected record with Sanger reads or an assembly. Check which regions the reads actually cover.</p>
    <div class="refs">{link("/docs/#workflows", "Cloning workflow guide", "more", "arrow")}{link(VIDEO, "Watch the CloneOne tutorial", "more", "play")}</div></div>
    {screenshot("restriction-sites")}</section>"""
    + tool_collection(CLONING)
    + f"""<section class="tint"><div class="wrap block split"><h2>Working with a protein-coding insert?</h2>
    <div><p>Review the translated product alongside the host context and sequence-based estimates of protein solubility.</p>
    {link("/protein-expression/", "Explore protein expression analysis", "more", "arrow")}</div></div></section>""",
)

page(
    "/protein-expression/",
    "Protein expression analysis",
    "Explore host compatibility, protein solubility, aggregation and targeting in the CloneOne protein expression profile.",
    intro(
        "CloneOne",
        "Protein expression analysis",
        "See how the properties of a protein relate to its expression host. Review sequence features, solubility estimates and regions prone to aggregation.",
        launch("Open protein analysis", APP + "/protein-analysis"),
    )
    + f"""<section class="wrap block split overview">
    <div><h2>Read the expression profile</h2>
    <p>In the web app, <strong>Protein Sequence Analysis</strong> combines molecular weight, theoretical pI and composition with a host comparison. The profile explains which sequence features contributed to each flag.</p>
    <p>Solubility estimates refer to overexpression in <i>E. coli</i>. The AGGRESCAN profile highlights regions of potential aggregation. These estimates cannot establish soluble yield or correct folding in a particular experiment.</p>
    <div class="refs">{link("/docs/#expression", "Protein expression guide", "more", "arrow")}{link("/research/#protein-evidence", "Evidence and model limits", "more", "arrow")}</div></div>
    {screenshot("protein-analysis")}</section>"""
    + tool_collection(EXPRESSION)
    + f"""<section class="tint"><div class="wrap block split"><h2>More detail on desktop</h2>
    <div><p><strong>Prokaryotic Expression Analysis</strong> compares bacterial contexts and reports the evidence behind localization and solubility estimates. The dedicated panel is available in the desktop app.</p>
    <div class="refs">{link("/downloads/", "Desktop download guides", "more", "arrow")}{link("/molecular-cloning/", "Explore molecular cloning", "more", "arrow")}</div></div></div></section>""",
)

page(
    "/tools/",
    "Scientific tools",
    "Browse CloneOne tools for molecular cloning and protein expression analysis, plus sequence analysis, RNA and genetic engineering.",
    intro(
        "CloneOne",
        "Scientific tools",
        "Choose a workflow or search the full directory of web tools.",
    )
    + f"""<section class="wrap block">{workflows()}<div class="row"><h2>All web tools</h2>{link("/docs/#desktop", "Desktop tools", "more", "arrow")}</div><div class="filters"><label>{icon("search")}<input type="search" id="search" aria-label="Search tools" placeholder="Search tools"></label>
<select id="group" aria-label="Filter by category"><option value="">All categories</option><option>Analysis</option><option>Design</option><option>Expression</option></select>
<span role="status" id="count"></span></div><div class="grid">{"".join(map(card, dict.fromkeys(["plasmid-design", "protein-analysis", "primer-design", "protein-targeting", *INFO])))}</div></section>""",
)


def bullets(rows):
    return "<ul>" + "".join("<li>" + esc(r) + "</li>" for r in rows) + "</ul>"


# Use PubMed records for these articles where access to the publisher is restricted.
ALT = {
    "NC-IUB nucleotide nomenclature": "https://pubmed.ncbi.nlm.nih.gov/2582368/",
    "Molecular Cell 18S rRNA study": "https://pubmed.ncbi.nlm.nih.gov/39947182/",
}
for slug, t in TOOLS.items():
    refs = "".join(
        link(ALT.get(r["label"], r["url"]), esc(r["label"]), "more", "out") for r in t["references"]
    )
    related = "".join(card(SLUGS[k]) for k in t["related_tool_ids"])
    category = esc(t["category"])
    if slug in CLONING:
        category = link("/molecular-cloning/", "Molecular cloning")
    elif slug in EXPRESSION:
        category = link("/protein-expression/", "Protein expression analysis")
    intro_html = intro(
        link("/tools/", "All tools") + " / " + category,
        esc(t["display_name"]),
        esc(t["summary"]),
        launch("Open in CloneOne", APP + "/" + slug),
    )
    page(
        "/tools/" + slug + "/",
        t["page_title"],
        t["meta_description"],
        intro_html
        + f"""
<section class="wrap block"><div class="split specs"><div><h2>Inputs</h2>{bullets(t["input_summary"])}</div>
<div><h2>Results and exports</h2>{bullets(t["output_summary"])}</div></div>
<div class="split specs"><div><h2>Method and limits</h2><p>{INFO[slug][-1]}</p>{link("/research/", "Validation overview", "more", "arrow")}</div>
<div class="refs"><h2>Research references</h2>{refs}</div></div>
<h2>Related tools</h2><div class="grid three">{related}</div></section>""",
        {
            "@type": "SoftwareApplication",
            "name": t["display_name"],
            "description": t["meta_description"],
            "applicationCategory": "ScienceApplication",
            "operatingSystem": "Web browser",
            "isAccessibleForFree": True,
        },
    )

page(
    "/downloads/",
    "Download CloneOne",
    "Compare CloneOne for macOS and Windows with the free Streamlit web app.",
    intro(
        "Version " + VERSION,
        "Download CloneOne",
        "Keep projects, source files and results in a local library, or use the free web app for a single session.",
    )
    + f'''<section class="wrap block"><div class="grid three">
<a class="card" href="/downloads/macos/">{icon("out")}<h2>macOS</h2><p>Apple silicon · macOS 13 or later</p><span class="more">Mac download guide {icon("arrow")}</span></a>
<a class="card" href="/downloads/windows/">{icon("out")}<h2>Windows</h2><p>64-bit Windows 10 or 11</p><span class="more">Windows download guide {icon("arrow")}</span></a>
<a class="card" href="{APP}">{icon("out")}<h2>Web app</h2><p>Streamlit Cloud · No installation</p><span class="more">Launch CloneOne {icon("out")}</span></a>
</div><p>Desktop availability depends on the published builds. Check the download panel on CloneOne Home for the current files and any applicable trial code.</p>
{link("/releases/", "Review release history", "more", "arrow")}</section>''',
)

for os, slug, desc, build, steps, command in [
    (
        "macOS",
        "macos",
        "Requires a Mac with Apple silicon (M1 or later) and macOS 13 Ventura or later.",
        "Apple silicon ZIP",
        "Extract the ZIP archive and move <strong>CloneOne.app</strong> into Applications. The current build is not Apple-notarized. If Gatekeeper blocks it, check with your IT team or use the web app.",
        f"shasum -a 256 CloneOne-{VERSION}-macos-arm64.zip",
    ),
    (
        "Windows",
        "windows",
        "Requires 64-bit Windows 10 or 11. The installer runs under your user account.",
        "Windows installer or portable ZIP",
        "Open the verified installer and follow its prompts. Launch CloneOne from the Start menu. For a portable copy, extract the ZIP first and open <strong>CloneOne.exe</strong>. The current build is unsigned. If SmartScreen warns you, check with your IT team or use the web app.",
        f"Get-FileHash .\\CloneOne-{VERSION}-windows-x64-setup.exe -Algorithm SHA256",
    ),
]:
    url = DOWNLOADS[slug]
    if url and not re.fullmatch(r"https://[A-Za-z0-9.-]+/[-a-zA-Z0-9_./%+]+", url):
        raise ValueError("Expected a permanent HTTPS download URL without credentials or a query")
    button = (
        launch("Download for " + os, url) if url else launch("Check downloads on CloneOne Home")
    )
    article(
        "downloads/" + slug,
        "Download CloneOne for " + os,
        desc,
        f"""
    <h2>Find the {build}</h2><p>On CloneOne Home, scroll to <strong>Download CloneOne</strong> and select <strong>{os}</strong>. If the download is unavailable, you can still use the tools in your browser.</p>
    <h2>Check the file</h2><p>Run this in {"Terminal" if slug == "macos" else "PowerShell"} from the download folder, using the actual filename. Compare the result with a trusted SHA-256 digest for that exact build. Stop if the digest is missing or different. A match checks file integrity but cannot confirm the publisher.</p>
    <pre><code>{command}</code></pre>{link(GH + "/blob/main/SECURITY.md", "Read the project security notes", "more", "out")}
    <h2>Install and open</h2><p>{steps}</p><p>If prompted, use the trial code on CloneOne Home when available. Choose a library folder in Settings or use <strong>Documents / CloneOne Library</strong>. Back up the entire folder, including its hidden index.</p>
    {link("/docs/#desktop", "Explore the desktop tools", "more", "arrow")}""",
        "Desktop · " + VERSION,
        button,
    )

page(
    "/docs/",
    "CloneOne documentation and tutorials",
    "Learn how to navigate CloneOne, inspect results, use desktop tools and save session exports. Watch the CloneOne tutorial on YouTube.",
    intro(
        "Documentation",
        "Using CloneOne",
        "Follow the "
        + link("/docs/#workflows", "molecular cloning")
        + " or "
        + link("/docs/#expression", "protein expression analysis")
        + " guide, or explore the "
        + link("/docs/#desktop", "desktop library")
        + ".",
    )
    + f'''
<div class="wrap block"><div class="split specs" id="tutorial"><div><h2>Start a web session</h2>
<ol><li>Open <strong>Tools</strong> and choose a workspace. Basic Tools separates prokaryotic and eukaryotic analyses.</li>
<li>Paste a public example or upload a supported file. Keep confidential, clinical and identifiable data off the public app.</li>
<li>Review the settings, run the analysis and check the warnings and evidence labels.</li>
<li>Export results before resetting a tool, switching workspaces or leaving the session. Web projects are temporary.</li></ol>
{link("/tools/", "Browse the tool directory", "more", "arrow")}</div>
<a class="video" href="{VIDEO}"><span class="tile">{icon("play")}</span><small>CloneOne tutorial 01 · BioTools Explained</small><h2>Codon optimisation and restriction cloning</h2>Watch on YouTube {icon("out")}</a></div>
<h2>Web app screenshots</h2><div class="shots">{gallery()}</div>
<article class="prose">
<h2 id="workflows">Molecular cloning</h2>
<p>Find these stages under <strong>Tools → Cloning Workflow</strong>. For molecular cloning, start with the coding sequence (CDS) or RNA workspace appropriate to the record.</p>
<h3>CDS Expression Cloning</h3>
<p>The {link("/tools/codon-optimization/", "GOI Optimization Tool")} records changes to the gene of interest. The <strong>GOI Cloning Tool</strong> presents restriction cloning, Gibson Assembly, Golden Gate and homology or recombination options. The design record keeps the selected strategy with the proposed construct.</p>
<p><strong>Final Construct Validation</strong> brings annotations, junctions, reading frames and the map together for review. <strong>Suggested Cloning Primers</strong> provides primer tables and amplicon records associated with that construct. <strong>AI Review</strong> previews an optional advisory request. It cannot change or approve the sequence.</p>
<h3>RNA Expression Cloning</h3>
<p>The {link("/tools/rna-expression-cloning/", "RNA workspace")} separates the transcript from the DNA cassette and retains processing annotations. {link("/tools/rna-final-construct-validation/", "RNA Final Construct Validation")} displays orientation, annotated boundaries and the final map.</p>
<h3>Sequenced Construct Validation</h3>
<p>Under Post-application Tools, compare a reference with multiple Sanger reads, AB1 chromatograms, whole-plasmid assemblies or raw FASTQ data. Inspect coverage, trace quality and reported sequence differences. A missing read leaves a region unresolved.</p>
<h2 id="expression">Protein expression analysis</h2>
<p>In the web app, open {link(APP + "/protein-analysis", "Protein Sequence Analysis")}. The expression profile brings together three kinds of information.</p>
<dl><dt>Protein properties</dt><dd>Review the sequence length, molecular weight, theoretical isoelectric point and amino acid composition. Confirm that the record represents the product you intend to describe.</dd>
<dt>Host compatibility</dt><dd>The report relates sequence features to the selected host and intended product. A flag explains a possible mismatch. It does not measure expression levels.</dd>
<dt>Solubility and aggregation</dt><dd>The solubility panel summarizes estimates for <i>E. coli</i> overexpression. The aggregation plot locates individual regions along the sequence. A whole-protein estimate and a local peak answer different questions.</dd></dl>
<p>For eukaryotic localization questions, {link("/tools/protein-targeting/", "Protein Targeting &amp; Secretion Analysis")} reports candidate motifs. See the {link("/research/#protein-evidence", "model limits")} before interpreting these findings.</p>
<h2 id="desktop">Desktop library and tools</h2>
<p>Choose a project and folder, select an item and open a tool from the toolbar. Inspect map, sequence, features and history in the viewer. Generated files stay linked to their source items. The desktop toolbar also includes the following tools.</p>
<dl>
<dt>Sequence Alignment</dt><dd>Compare two records with Needleman–Wunsch alignment and affine gaps, or compare several with a progressive alignment and a neighbour-joining guide tree. Gap placement depends on the model.</dd>
<dt>Sequence GC Calculator</dt><dd>View the base composition of a region, GC content across sliding windows and cumulative GC skew. The selected window changes the resolution of the plot.</dd>
<dt>RNA Analysis</dt><dd>Inspect classification, composition, predicted secondary structure and duplex thermodynamics. Treat the calculated fold as a model.</dd>
<dt>RNA Gene Optimization</dt><dd>Review RNA orientation and annotation alongside the expression context. The cassette view distinguishes the supplied regulatory and processing components.</dd>
<dt>Prokaryotic Expression Analysis</dt><dd>Review the protein and coding sequence in the selected host context. The evidence panel separates sequence-derived properties from estimates of expression compatibility.</dd>
<dt>Final Construct Annotation</dt><dd>Review feature positions, strands and labels on the assembled sequence and inspect how they appear on the construct map.</dd>
<dt>Lambda Red Recombineering</dt><dd>This genetic engineering workspace summarizes a proposed locus change and the expected products. It distinguishes sequence-level evidence from outcomes that require experimental confirmation.</dd></dl>
{link("/downloads/", "Desktop requirements", "more", "arrow")}
<h2>Scientific guides</h2><p>Open <strong>Resources</strong> in the app for 19 learning tracks. The Cloning Strategy guide compares assembly concepts, Genome Integration discusses organism-specific considerations, and CRISPR-Cas Systems explains system families. These guides are educational and await independent review.</p>
<h2>File limits in the web app</h2><p>Each plasmid, vector or insert may be up to 1 MB. Genome files may be up to 25 MB. The session limit is 30 MB across files. Compressed archives are unsupported.</p>
{launch()}</article></div>''',
)

article(
    "research",
    "Methods and validation",
    "The evidence depends on the output. A published comparison for one calculation does not establish accuracy for every result in that tool.",
    f"""
<h2>Published reference comparisons</h2>
<p>CloneOne checks translation and open reading frames against curated pBR322 coding regions and NCBI genetic codes. Selected restriction coordinates are compared with published pBR322 and pUC19 maps. These checks cover specific records.</p>
<h2 id="protein-evidence">Protein expression evidence</h2>
<p>The expression profile combines rule-based host comparisons with sequence-based models. CloneOne implements the Wilkinson–Harrison model, the Solubility-Weighted Index (Bhandari et al., 2020) and the AGGRESCAN a3v scale. The project tests the implementations internally. It has not benchmarked those predictions against measured solubility or aggregation.</p>
<p>Protein mass was compared with UniProtKB records P00698, P69905, P02769 and P00760. All four differed by less than 1 Da. Extinction coefficient checks use Gill and von Hippel (1989). The theoretical pI has internal tests, and the instability index lacks an independent benchmark.</p>
<h2>RNA folding and thermodynamics</h2>
<p>RNA reference cases include the published mfold 3.0 yeast tRNA-Phe example from Zuker, Mathews and Turner (1999) and thermodynamic tables from SantaLucia and Hicks (2004).</p>
<h2>Other kinds of evidence</h2>
<dl><dt>Cross-checks</dt><dd>Another implementation or transcription of the same model can reveal coding errors, while sharing the assumptions of the original model.</dd>
<dt>External calculations</dt><dd>Primer3 handles primer selection and melting temperatures. CloneOne tests how it passes settings and reports the method.</dd>
<dt>Internal tests</dt><dd>These check software behavior, including feature rendering, cassette checks and input handling. They do not measure biological accuracy.</dd>
<dt>Heuristics and pending review</dt><dd>Codon preferences and motif screens provide estimates. Independent scientific review of the CRISPR rules and educational guides remains pending.</dd></dl>
<h2>Use in research</h2><p>Use CloneOne for in-silico research only. Review assumptions and verify findings experimentally. Clinical or diagnostic decisions are outside its scope.</p>
<div class="refs">{link(GH + "/blob/main/VALIDATION_STATUS.md", "Full validation record", "more", "out")}{link("/tools/", "Methods and references by tool", "more", "arrow")}{link("/citation/", "How to cite CloneOne", "more", "arrow")}</div>""",
    "Research",
)

article(
    "citation",
    "Cite CloneOne",
    "Use the version you ran. The citation below follows the project’s CITATION.cff metadata.",
    f"""
<h2>Suggested citation</h2><blockquote id="citation">Abdullah, S. (2026). {esc(TITLE)} (Version {VERSION}) [Computer software]. GitHub. {GH}</blockquote>
<button id="copy" class="btn secondary">{icon("copy")} Copy citation</button><span id="feedback" role="status"></span>
<h2>In your methods section</h2><p>Record the tool name, software version, web or desktop platform, access date, relevant settings and reference database versions. Include the original method papers for calculations you report.</p>
<div class="refs">{link(GH + "/blob/main/CITATION.cff", "Citation metadata on GitHub", "more", "out")}{link("/research/", "Methods and validation", "more", "arrow")}</div>""",
    "Research",
)

article(
    "releases",
    "Release history",
    "Highlights from the CloneOne changelog. A source release may precede the corresponding desktop installer.",
    f"""
<h2>2.21.0 · 19 December 2026</h2><p>Windows support, release checksum tooling and additional scientific reference checks. The repository documents the open-source release under GPL-3.0-or-later.</p>
<h2>2.20.0 · 21 November 2026</h2><p>The native Mac application introduced a project library with local files, a sequence viewer and links between results and source items.</p>
<h2>1.3.1 · 10 September 2026</h2><p>Restored scientific workflows, translations and regression coverage while retaining navigation and input fixes.</p>
<h2>1.3.0 · 9 September 2026</h2><p>Updates to input identity, expression host selection and the interface followed revisions to RNA and protein analysis.</p>
{link(GH + "/blob/main/CHANGELOG.md", "Complete changelog", "more", "out")}""",
    "Software",
)

article(
    "contact",
    "Contact",
    "For useful bug reports, include the app version, platform, tool name and steps to reproduce the issue with synthetic data.",
    f"""
<h2>Questions and feedback</h2><p>General enquiries · <a href="mailto:contact@cloneone.de">contact@cloneone.de</a></p>
<p>Technical support · <a href="mailto:support@cloneone.de">support@cloneone.de</a></p>
<p>Privacy requests · <a href="mailto:privacy@cloneone.de">privacy@cloneone.de</a></p>
<h2>Report a software issue</h2><p>Use GitHub for public bugs. Report security issues privately to the support address. Never include private sequences, patient data, passwords or confidential files.</p>{link(GH + "/issues", "Open GitHub Issues", "btn primary", "out")}""",
)

article(
    "privacy",
    "Privacy policy",
    "Draft for operator approval before publication. This page covers cloneone.de and explains when you leave this site.",
    f"""
<h2>Controller</h2><p>[Confirm the controller’s full legal name, address, representative and any data protection officer.] Contact <a href="mailto:privacy@cloneone.de">privacy@cloneone.de</a>.</p>
<h2>Hosting and preferences</h2><p>Checkdomain hosts the static pages. Server requests may include an IP address, timestamp, requested path and browser information. [Confirm logging, purposes, legal bases, recipients, locations, transfers and retention with the hosting provider.]</p>
<p>When you change the theme, your browser saves the choice locally under <code>cloneone-theme</code>. Clear site data to remove it. The site includes no analytics scripts, embedded video players or sequence upload forms.</p>
<h2>External services</h2><p>Launching CloneOne opens a separate Streamlit Cloud service. Consult its {link(GH + "/blob/main/PRIVACY.md", "privacy information")} before using it. Other links open GitHub, YouTube and scientific resources, which handle requests under their own policies.</p>
<h2>Contact and rights</h2><p>[Confirm email handling, retention, lawful bases, applicable rights, how to exercise them, supervisory authority and effective date.]</p>""",
    "Legal draft",
)
article(
    "impressum",
    "Impressum",
    "Entwurf zur Freigabe vor Veröffentlichung. Angaben zum Betreiber von cloneone.de.",
    """
<h2>Diensteanbieter</h2><p>[Vollständigen Namen, gegebenenfalls Rechtsform und vertretungsberechtigte Person bestätigen.]</p>
<p>[Straße, Hausnummer, Postleitzahl, Ort und Land bestätigen.]</p>
<h2>Kontakt</h2><p>E-Mail · <a href="mailto:contact@cloneone.de">contact@cloneone.de</a><br>[Weitere Kontaktmöglichkeit ergänzen.]</p>
<h2>Weitere Angaben</h2><p>[Register und Registernummer, Umsatzsteuer-ID, Aufsichtsbehörde und redaktionell verantwortliche Person prüfen und gegebenenfalls ergänzen.]</p>""",
    "Legal draft",
)
(OUT / "robots.txt").write_text("User-agent: *\nAllow: /\nSitemap: " + SITE + "/sitemap.xml\n")
(OUT / "sitemap.xml").write_text(
    '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
    + "".join(f"  <url><loc>{SITE}{p}</loc></url>\n" for p in PAGES)
    + "</urlset>\n"
)
print(f"Built {len(PAGES)} pages for CloneOne {VERSION}")
