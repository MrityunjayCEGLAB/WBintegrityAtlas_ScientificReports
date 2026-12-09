# Public western-blot identity-relabel cases: sources and method (fetched 2026-11-25)

Output: `cases_public_documented.tsv` (81 rows). Every row has a source_url and a quote that the build script
confirmed is a verbatim substring of the saved page text (whitespace-normalised), at most 40 words.
Where an ORI sentence exceeded 40 words, the trailing 40 words were used (still contiguous).

## Counts
- Total rows: 81 (ORI 45; retraction notices 16; correction/erratum notices 18; expression of concern 2)
- is_identity_relabel = yes: 74; no: 7 (duplication or different-experiment reuse, no protein-identity statement)
- yes-rows with both claimed and source gene symbols: 38
- Distinct source pages: 39 (ORI case pages: 8; PMC notices: 31)
- ORI rows are grouped by respondent. A single ORI page lists many figure-level findings and some papers,
  so rows are not independent papers.

## What was read
1. ORI: https://ori.hhs.gov/case_summary lists only 28 case pages (the `?page=` parameter was ignored). All 28 were
   downloaded to raw/ori/ (.html and stripped .txt). Rows were taken from Eckert, Zhang, Subbaramaiah, Wang (Zhiwei),
   Martin, Ke, Leong, Andrade, Chang, Fernandez.
   - Dannenberg and Sun H-B pages repeat the Subbaramaiah and Leong findings, so they were not double-counted.
   - Spirli was read but only has same-protein lane duplication, so it was not included.
   - Older ORI cases are not on that listing (not found).
2. Europe PMC search (REST, PUB_TYPE retraction / erratum / expression of concern AND blot AND relabel/mislabel
   phrases) gave 432 notices. Full text came from NCBI PMC efetch XML (raw/epmc/*.txt, 429 files). I regex-filtered
   them (raw/epmc_candidate_sentences.txt) and hand-read the hits. About 31 notices gave usable rows.
   Source URLs are https://pmc.ncbi.nlm.nih.gov/articles/PMCxxxx/.
3. Retraction Watch database (https://gitlab.com/crossref/retraction-watch-data/-/raw/main/retraction_watch.csv,
   68 MB, 74,070 rows, downloaded OK). Its Notes column holds mostly links, not notice text (21k non-empty).
   Keyword filtering of Notes gave 0 hits for blot/relabel, and Reason has no protein-level detail. It was used for
   nothing in the TSV. The CSV was deleted to keep the folder small.

## Failed, blocked or incomplete
- The Europe PMC fullTextXML endpoint took about 60 s per request, so I switched to NCBI efetch (fast).
- Three extra Europe PMC query batches (broader "labeled as / should have been labelled / same bands different
  protein" phrasing) were started but ran too slowly (several minutes per query) and were stopped.
  The candidate pool is therefore not exhaustive. Many more correction notices likely exist.
- Not done: Crossref API retraction-notice text, PLOS/JBC/eLife notice sites directly, ORI Newsletter,
  other institutional reports. Crossref responded (HTTP 200) but holds no notice body text.
- No explicit rate-limit errors were seen. Requests were serial or low-concurrency.

## Caveats
- Gene symbols (gene_symbol_claimed / gene_symbol_source / human_ortholog_symbol) are MY annotation of the protein names
  in the quote, not taken from the source. Ambiguous names (ERK1/2, p44, Hsp90, tubulin, PKM2) use a best-guess
  symbol or are left blank. Non-human organism-specific genes (rice, citrus, Mycobacterium) have no ortholog symbol.
  human_ortholog_symbol is filled only for mouse/rat rows.
- organism is kept only if the notice or page text itself names it. Otherwise it is "not stated".
- `year` is the paper year (ORI rows only). For PMC rows `notice_year` is the notice year, and the paper year is
  left blank because it was not parsed.
- Several correction notices describe honest labelling errors, not misconduct. is_identity_relabel means only that
  the official text says the band/panel labelled protein A was actually protein B (or another protein).
- ORI statements like "same source image" for differently labelled proteins are counted as yes
  because ORI itself calls them relabelled or reused. Where the page does not name the real protein,
  source gene is blank.
- Row PMC (PMC12776634) and some retractions quote findings by third parties (PubPeer) as reported in the journal notice.
