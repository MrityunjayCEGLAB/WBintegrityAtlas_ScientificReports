# CPTC antibody portal (step 52b) - NOT harvested
- https://antibodies.cancer.gov/ redirects to the DCTD page (raw/dctd_antibodies_page.html); the browse page https://antibodies.cancer.gov/browse (raw/browse.html, fetched 2026-12-01)
  is a JavaScript DataTable fed by a session/CSRF-token POST endpoint (/browse/fetchData, seen in /assets/js/antibody_table.js). We did not harvest it.
- Portal statistics (raw/dctd_characterization_program.html, updated 1 Sep 2026): 986 antibodies, 611 antigen targets.
- Portal filters show WB categories (tissue/cell lysate, recombinant protein, over-expressed protein, HPA lysate) with calls Positive / Negative / Presumed Positive (with additional bands);
  observed band sizes appear only in annotated images, not as a downloadable table.
- Used instead: UniProt CPTC cross-references (403 human proteins; step 41) as a catalogue flag only.
