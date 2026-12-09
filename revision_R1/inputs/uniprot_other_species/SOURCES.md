# UniProt per reference proteome (downloaded 1 Dec 2026, step 53a)
- `<species>_features.tsv.gz`: https://rest.uniprot.org/uniprotkb/stream?query=proteome:<UP id>&format=tsv&compressed=true&fields=accession,reviewed,gene_primary,organism_id,
  protein_existence,mass,length,ft_signal,ft_transit,ft_propep,ft_init_met,ft_chain,ft_peptide,ft_carbohyd,ft_lipid,cc_subcellular_location,xref_antibodypedia,xref_abcd,
  xref_interpro,xref_pfam,ft_domain,ft_repeat,ft_zn_fing,ft_transmem,ft_compbias,ft_region,ft_coiled
  Proteomes: human UP000005640, mouse UP000000589, cow UP000009136, chicken UP000000539, fly UP000000803, yeast UP000002311 (all entries of the proteome; analyses keep the atlas accessions).
- `<species>_antibodypedia.json.gz`: same proteome AND database:antibodypedia, fields accession,gene_primary,xref_antibodypedia, JSON (carries 'N antibodies from M providers').
  Non-empty for human and mouse only (cow, chicken, fly, yeast: 0 entries).
- Licence: CC BY 4.0 (UniProt).
