# CloneOne website

The static website lives in `public/`. Only its contents belong on the cloneone.de webspace. The scientific application continues to run at [cloneone.streamlit.app](https://cloneone.streamlit.app). The website has no sequence input, backend, package manager, tracking scripts or third-party assets loaded at page view.

## Preview

From the repository root, run the following command and open [the local homepage](http://127.0.0.1:8080/). Use Ctrl+C to stop the server. Links are relative to the web root, so opening the files directly in Finder will not resolve all assets.

```bash
python3 -m http.server 8080 --bind 127.0.0.1 --directory website/public
```

[Checkdomain upload and HTTPS instructions](DEPLOYMENT.md) include the publication checklist and the optional, inactive deployment template.

## Edit and verify

- Edit the text, templates and optional download links in `website/build.py`. Edit CSS and JavaScript directly in `website/public/assets/`. The builder overwrites generated HTML, robots.txt and sitemap.xml. It never removes obsolete pages. Review any files flagged by the checker.
- Use Python 3.11 or newer from the repository root. No Python packages are needed for the website. No Python runs on Checkdomain.
- Run the commands below. The third command is optional and contacts external services. It requires curl. An HTTP success code confirms a response, not an interactive scientific result. Mail delivery requires separate testing.
- Keep generated files under `website/public/` with the source changes so they are ready to upload.

```bash
python3 website/build.py
python3 website/verify.py
python3 website/verify.py --external
```

The checker crawls the site from the homepage, checks fragments, image and script paths, tool launch links, canonical URLs, social metadata, sitemap coverage and the upload file list. Preview the navigation, theme, search, filters and citation copy button in a browser after changes. Preview a phone width as well.

## Content sources

| Content | Source and update notes |
| --- | --- |
| Main workflows | The molecular cloning and protein expression pages group related web tools with the `CLONING` and `EXPRESSION` lists. See `cloneone/ui/protein_analysis.py` and `cloneone/desktop/tools/prokaryotic_expression.py` for platform differences. |
| Public scientific tools | `cloneone/data/public_tools.json` supplies names, slugs, summaries, inputs, outputs, references and related links. The builder checks that each tool has a matching entry in `INFO`. Static directory URLs have trailing slashes. Streamlit links use the original top-level slug. |
| Methods and limits | `VALIDATION_STATUS.md`, `README.md`, and `docs/SCIENTIFIC_REVIEW_PACKET.md`. Review the manually summarized claims whenever evidence changes. Two publisher links use PubMed records for the same articles, [PMID 2582368](https://pubmed.ncbi.nlm.nih.gov/2582368/) and [PMID 39947182](https://pubmed.ncbi.nlm.nih.gov/39947182/). |
| Workspaces and desktop tools | `cloneone/ui/showcase.py`, `cloneone/ui/workbench.py`, `cloneone/desktop/tool_catalog.py` and the desktop tool screens. These descriptions do not imply extra public Streamlit routes. |
| Citation and release history | The builder reads the title and version from `CITATION.cff`. Review the year, authorship, platform requirements, download names and changelog highlights against `CHANGELOG.md` before each release. |
| Downloads | `cloneone/distribution.py`, `cloneone/ui/showcase.py` and `SECURITY.md`. With empty `DOWNLOADS` values the buttons open the app's Home page. For a released build, set the appropriate entry to a verified permanent public HTTPS asset URL. Never use temporary links, access tokens or private CI artifacts. Review the content for signing and checksum changes. |
| Images and tutorial | The repository logo comes from `assets/cloneone_logo.png`. Three screenshots capture local CloneOne 2.21.0 tool screens without user records. The decorative DNA and protein illustration is original and represents no particular structure. The social preview is a 1200 × 630 image of the homepage design. The supplied YouTube tutorial is linked through `VIDEO`. |
| Contact and legal | Public mailboxes come from `cloneone/legal.py` and `SECURITY.md`. The website has independent legal drafts pending approval. |

Building this directory does not import the application, run its calculation engines, change the software licence or configure deployment.
