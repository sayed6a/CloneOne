# CloneOne web discoverability and direct-tool deployment

CloneOne 2.19.0 registers thirteen stable top-level Streamlit routes while retaining
the existing Home and Tools interface. Every route resolves through
`cloneone/data/public_tools.json` and invokes the same UI component and
scientific service as the corresponding in-application tool.

## Public route map

| Public tool | Streamlit route | Canonical cloneone.de path |
|---|---|---|
| GOI Optimization Tool | `/codon-optimization` | `/tools/codon-optimization` |
| ORF Finder | `/orf-finder` | `/tools/orf-finder` |
| Translate | `/dna-translation` | `/tools/dna-translation` |
| Complement and Reverse | `/reverse-complement` | `/tools/reverse-complement` |
| Protein Sequence Analysis | `/protein-analysis` | `/tools/protein-analysis` |
| Design Primers | `/primer-design` | `/tools/primer-design` |
| Find Restriction Sites & Map | `/restriction-sites` | `/tools/restriction-sites` |
| Illustrate Plasmid/Vector/Multiple CDS | `/plasmid-map` | `/tools/plasmid-map` |
| Design and Generate Plasmid/Vector | `/plasmid-design` | `/tools/plasmid-design` |
| CRISPR-Cas Guide RNA and PAM Finder | `/crispr-guide-finder` | `/tools/crispr-guide-finder` |
| Eukaryotic CDS & Transcript Analysis | `/eukaryotic-sequence-analysis` | `/tools/eukaryotic-sequence-analysis` |
| Protein Targeting & Secretion Analysis | `/protein-targeting` | `/tools/protein-targeting` |
| Eukaryotic Expression Cassette Validator | `/eukaryotic-cassette-validator` | `/tools/eukaryotic-cassette-validator` |

Streamlit's `st.Page` pathnames are top-level and cannot contain `/`. The nested
`/tools/<slug>` paths therefore belong to the server-rendered `cloneone.de`
website, not the Community Cloud application.

## One authoritative registry

`cloneone/data/public_tools.json` owns each public tool's identifier, route,
title, description, search phrases, input/output summary, related tools,
references and allowlisted handler identifier. `cloneone/public_tools.py`
validates the registry and resolves handlers lazily through a fixed Python
allowlist. The registry must never contain sequence data, filenames, results,
session identifiers, email addresses or IP addresses.

Generate the website-facing manifest with centrally configured URLs:

```bash
CLONEONE_PUBLIC_SITE_BASE_URL=https://cloneone.de \
CLONEONE_PUBLIC_APP_BASE_URL=https://cloneone.streamlit.app \
cloneone --web-manifest > cloneone-public-tools.json
```

The generated records contain canonical URLs, application URLs and truthful
`SoftwareApplication` JSON-LD. The cloneone.de build should consume this output
or the packaged registry rather than maintaining a second tool list.

## cloneone.de requirements

For every canonical `/tools/<slug>` page:

1. Render the title, description, scientific scope, expected inputs/outputs,
   limitations and source links in the initial server response.
2. Include one self-referencing canonical URL.
3. Include accurate Open Graph/Twitter metadata and the registry-derived
   `SoftwareApplication` JSON-LD.
4. Link prominently to the matching working Streamlit route.
5. Link related tools with ordinary crawlable anchors.
6. Do not put biological inputs or calculated results in query strings, URLs,
   metadata or analytics.

The cloneone.de server must publish `robots.txt` and `sitemap.xml` at the domain
root and include the thirteen canonical pages. Streamlit static-file serving is
mounted below `/app/static/`, so it is not an accurate host for the domain-root
SEO files. Submit the sitemap through the relevant search-console accounts only
after the canonical pages are public and validated.

## First-release security boundary

The 2.19.0 deployment uses ordinary links between cloneone.de and the
Streamlit application. It does not embed the application in a cross-origin
iframe and does not weaken XSRF cookies or broaden CORS origins. Cross-origin
embedding can be considered only after upload, cookie, browser and security
testing on the final hosts.

Direct-route analytics are disabled by default. Setting
`CLONEONE_PUBLIC_ANALYTICS_ENABLED=true` enables one content-free view event per
tool and session. The event contains only the allowlisted event name, tool ID
and CloneOne version—never user content or identifying data.

## Release verification

- Run the complete test suite and direct-route UI smoke tests.
- Run `cloneone --doctor` and `cloneone --deployment-check`.
- Inspect `cloneone --web-manifest` for HTTPS URLs and all thirteen slugs.
- Test every direct Streamlit URL in a fresh browser session.
- Validate canonical, Open Graph and JSON-LD output on cloneone.de.
- Validate root `robots.txt`, `sitemap.xml` and the custom website 404 response.
- Confirm the Streamlit deployment retains XSRF protection and contains no
  cross-origin iframe relaxation.

## Authoritative platform references

- [Streamlit multipage navigation](https://docs.streamlit.io/develop/concepts/multipage-apps/page-and-navigation)
- [Streamlit `st.Page`](https://docs.streamlit.io/develop/api-reference/navigation/st.page)
- [Streamlit Community Cloud search indexability](https://docs.streamlit.io/deploy/streamlit-community-cloud/share-your-app/indexability)
- [Google canonical URLs](https://developers.google.com/search/docs/crawling-indexing/consolidate-duplicate-urls)
- [Google sitemap guidance](https://developers.google.com/search/docs/crawling-indexing/sitemaps/build-sitemap)
- [Google SoftwareApplication structured data](https://developers.google.com/search/docs/appearance/structured-data/software-app)
