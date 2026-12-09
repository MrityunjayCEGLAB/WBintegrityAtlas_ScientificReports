# Antibody Registry - per-species sample (downloaded 1 Dec 2026, step 53a)
- Public full-text search API https://www.antibodyregistry.org/api/fts-antibodies?q=<gene>&page=N&size=100 (no key; 0.6 s between requests; the anonymous API refuses pages > 5, so at most 500 records per gene).
- Sample: 150 Swiss-Prot gene symbols per atlas species (random, seed 53; list in raw/<species>/_sample_genes.txt). Records count when abTarget equals the gene symbol (case-insensitive) and
  targetSpecies names the species. Licence: CC0. Cite RRID:SCR_006397 with the access date.
