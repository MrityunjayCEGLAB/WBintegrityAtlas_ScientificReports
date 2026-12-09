# pumba_backend_crosscheck: provenance (round 8, 30 Nov 2026)
- One JSON per UniProt accession from the public PUMBA server: https://pumba.dcsr.unil.ch/backend/merge-protein/<ACCESSION>/organism/human (the endpoint used by the authors' code,
  https://github.com/UNIL-PAF/pumba-datamining, R/functions/datasets.R). Retrieved 30 Nov 2026 by code/42_pumba_bands_and_crosscheck.py, sequentially with a 1-s pause.
- Content: for each cell line (HCT, K562, U2OS, HEK293, HeLa) the merged profile 'theoMergedProtein' with 'intensities' over 'theoMolWeights' (log10 kDa).
- Used only to cross-check our extraction from the deposited raw data (PRIDE PXD026750, CC0). PUMBA: Mylonas et al. J Mol Biol 2023;435:167933 (ref 60).
