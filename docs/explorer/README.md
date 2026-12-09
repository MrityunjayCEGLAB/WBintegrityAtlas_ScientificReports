# WB-IntegrityAtlas Explorer

A static, dependency-free web app (plain HTML/CSS/JS, no build step, no external requests) for exploring
WB-IntegrityAtlas molecular-weight neighbourhoods. It is an evidence-prioritisation aid, not a misconduct detector.

Files: `index.html`, `app.js` (UI + core maths), `style.css`, `data/` (JSON per dataset), `test_explorer.js` (node check).

**User guide:** [`EXPLORER_USER_GUIDE.md`](EXPLORER_USER_GUIDE.md) describes every input and where to enter it, each tab and output, and recommended workflows.

## Run locally

Browsers block `fetch()` from `file://`, so serve the folder:

    cd docs/explorer
    python3 -m http.server 8000

then open http://localhost:8000/ .

## Online version (GitHub Pages)

The Explorer is published at
https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/explorer/
and is redeployed by `.github/workflows/pages.yml` whenever `docs/` changes on the default branch (`master`). All URLs in the app are relative, so the online and local versions behave identically.

## Validate the maths

    node test_explorer.js

The same functions used by the page (`ecnAt`, `windowCount`, ...) are exported from `app.js` and compared with
`reference_checks` in each data file. Note: the JSON stores masses rounded to 0.001 kDa, while the Python reference
used full-precision masses, so ECN agrees to about 2e-5 relative (not 1e-6) and window counts can differ by one at
exact boundaries; the test accounts for this. Re-exporting masses with more decimals would give exact agreement.
