# iedb: provenance (round 9, 30 Nov 2026)
- `bcell_human_linear_positive_<offset>.json`: Immune Epitope Database query API (https://query-api.iedb.org/bcell_search), filters source_organism_iri = NCBITaxon:9606, structure_type = Linear peptide,
  qualitative_measure like Positive*; fields bcell_id, structure_id, linear_sequence, parent_source_antigen_iri/name, assay_names, host_organism_name, qualitative_measure, pubmed_id,
  antibody_isotype; 6 pages of up to 10,000 records (54,353 assays), downloaded 30 Nov 2026. Cite Vita R et al. Nucleic Acids Res 2025 (ref 81). IEDB data are freely available.
- `bcell_full_v3.zip` (0 bytes) is an aborted bulk download and is not used.
- Used by code/45b_iedb_epitope_sharing.py.
