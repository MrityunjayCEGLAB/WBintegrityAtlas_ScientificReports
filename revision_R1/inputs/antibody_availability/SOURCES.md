# antibody_availability: provenance (round 8, 30 Nov 2026)
- `uniprot_human_antibody_xrefs.json`: UniProt REST stream, query `proteome:UP000005640`, fields accession, gene_primary, reviewed, xref_antibodypedia, xref_cptc, xref_abcd, format JSON
  (https://rest.uniprot.org/uniprotkb/stream?query=proteome:UP000005640&fields=accession,gene_primary,reviewed,xref_antibodypedia,xref_cptc,xref_abcd&format=json), downloaded 30 Nov 2026; 263,886 entries.
- The Antibodypedia cross-reference carries the property "N antibodies from M providers" (for GAPDH: 2879 antibodies from 61 providers). Antibodypedia: Björling E, Uhlén M. Mol Cell Proteomics 2008;7:2028-2037 (ref 76).
- UniProt data: CC BY 4.0. Used by code/41_antibody_availability.py (results/41_antibody_availability/).
