# antibody_registry: provenance (1 Dec 2026)
- Antibody Registry (https://www.antibodyregistry.org; RRID source), public search API `/api/fts-antibodies?q=<term>&page=<n>&size=100`, no key. Queried on 1 Dec 2026
  for the 1,712 human proteins with no Antibodypedia entry (step 41): gene symbol first, then UniProt accession if no record matched.
- A record is kept only if its target UniProt ID equals the protein's accession or its target name equals the gene symbol.
- `raw/`: one JSON per query page (cache). `registry_hits_for_antibodypedia_zero.tsv`: 3,067 matching records for 394 proteins.
- Limit: without a login the API returns at most 5 pages (500 records) per query; 6 broad queries (TRA, OR1P1, OR1R1, OR2I1, OR2T7, OR4A8) were truncated at 500.
