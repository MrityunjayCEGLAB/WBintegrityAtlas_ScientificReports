# Observed / apparent SDS-PAGE molecular weight sources (probed 2026-11-26)

Main output: `observed_mw_merged.tsv` (one row per protein x source; see "Merged table" at the end).

## A. Obtained and used (open data)

### A1. PUMBA - Mylonas et al. J Mol Biol 2023;435:167933 (online Dec 2022; doi:10.1016/j.jmb.2022.167933; PMID 36581244) - MAIN SOURCE
- What: whole-lane 1D SDS-PAGE, about 46 slices per lane, LC-MS/MS of every slice. The MW of each slice is calibrated internally (cubic fit of log10 MW against slice number). Five human cell lines (HeLa, HEK293, HCT116, U2OS, K562) and mouse NIH3T3, with 3-4 replicate lanes each (15 human runs, 3 mouse runs).
- Web viewer: https://pumba.dcsr.unil.ch/ (per-protein only, no bulk download button).
- Bulk data: PRIDE PXD026750, licence CC0. https://ftp.pride.ebi.ac.uk/pride/data/archive/2023/01/PXD026750/ contains six MaxQuant_<cell>.zip files (0.6-2.8 GB each, about 12 GB in total) plus RAW files.
- Downloaded: only `proteinGroups.txt`, `experimentalDesignTemplate.txt`, `parameters.txt` and `summary.txt` from each zip, taken by HTTP range requests (the EBI server gave only about 20 KB/s per connection, so the requests ran in parallel). Also saved: the calibration coefficients per run from the site's public backend (`https://pumba.dcsr.unil.ch/backend/dataset`, one request) as `raw/pumba_PXD026750/pumba_backend_dataset.json`.
- Processing: for each protein group and run, the profile is the MaxQuant "Intensity <run>-<slice>" values (SILAC L+H summed, contaminants and reverse hits removed). Peak = the slice with the highest intensity, refined to the intensity-weighted mean of that slice and its two neighbours. The refined slice is converted to MW with the run's calibration polynomial. Secondary peaks (>=30% of the main peak and >=4 slices away) are flagged. Per protein: geometric median over runs, plus the min-max range.
- Sanity check: GAPDH 37.0 kDa (36.1 calculated), ACTB 41.6 (41.7), VIM 52.8 (53.7), LAMP1 89 (44.9 calculated, glycosylated), LAMP2 91 (45.0), EGFR 150 (134).
- Caveat: the calibration is internal (it is fitted to the calculated masses of the proteins in each slice), not prestained markers. So the values are "SDS-PAGE MW on a MS-calibrated scale". They are compressed toward the calculated mass at the high end and for heavily modified proteins, compared with bands read off marker ladders: EGFR 150 kDa (WB usually about 175), MKI67 278 (about 345-395), CANX 76 (about 90), TP53 49 (about 53). Glycosylation shifts are still captured (LAMP1 97 vs 45 calculated, CD63 42 vs 26, BSG 50 vs 42, ITGB1 104 vs 88). Only the main peak is used; cleaved, isoform and other proteoform peaks are only flagged in `notes`.
- Counts: human 10,099 protein groups (UniProt accessions; 9,274 seen in >=3 runs, 8,447 in >=2 cell lines). Mouse NIH3T3: 7,883. Reproducibility: median SD across runs of log10 MW is 0.0095 (about 2% CV). Distribution of apparent/calculated ratio (human): 5-95% = 0.68-1.34; 7.6% of proteins >1.25 and 9.4% <0.8.
- Cross-checks: mouse PUMBA vs ESBL (5,014 shared proteins, Spearman 0.91, 76% within 20%); human PUMBA vs SWISS-2DPAGE (340 shared, Spearman 0.93, 88% within 20%).
- Per-run values: `derived/pumba_apparent_mw_per_run.tsv.gz`. Per protein: `derived/pumba_apparent_mw.tsv`.

### A2. ESBL / NHLBI "MWRatios" - Yang et al. 2015 Am J Physiol Cell Physiol 309:C785 (PMID 26310816), mouse mpkCCD cells
- URL: https://esbl.nhlbi.nih.gov/Databases/MWRatios/ (download `Gene_Symbols_by_Ratio_Updated.xlsx`, 1.4 MB) and https://esbl.nhlbi.nih.gov/Databases/mpkFractions/ (`Proteomics_of_subcellular_fractions.xlsx`, abundances). No robots.txt. NIH intramural US-Government work, with no licence restriction stated (cite the paper).
- What: 5 differential-centrifugation fractions, each run on SDS-PAGE and cut into 43 slices for LC-MS/MS ("virtual Western blots"). Ratio of apparent to calculated MW per fraction for 8,417 RefSeq proteins.
- Processing: apparent MW = ratio x RefSeq calculated MW, with median and min-max across fractions. One isoform kept per gene (the one whose RefSeq MW is closest to the UniProt canonical mass). The full isoform table is `derived/esbl_mpkCCD_apparent_mw_all_isoforms.tsv`. Gene symbol is mapped to UniProt Swiss-Prot mouse (5,961 of 6,702 genes mapped).
- Caveat: some extreme ratios (up to 500x) are aggregates or proteins that stayed near the top of the gel. Filter on ratio_observed_calculated if needed.

### A3. SWISS-2DPAGE release 19.2 (SIB; frozen 2011)
- URL: https://ftp.expasy.org/databases/swiss-2dpage/ (`ch2d19_2.dat`, 3.1 MB). The interactive site has been discontinued (HTTP 410).
- Licence: copyright SIB. Free for non-profit use "as long as its content is in no way modified". A licence is required for commercial use. Our derived table reformats the data, so cite SWISS-2DPAGE and do not redistribute a modified copy without checking with SIB (legal@sib.swiss).
- What: experimental Mw of 2-D PAGE spots (and 1-D SDS-PAGE bands for HeLa nucleoli) from liver, plasma, CSF, cell lines and other samples. 392 human and 171 mouse UniProt entries, 4,309 spot rows in all species (`derived/swiss2dpage_spots.tsv`).
- Caveat: one protein can have many spots (isoforms, fragments, PTM forms). The merged table gives the median and the range.

### A4. Guan et al. 2015 Sci Rep 5:13370 (CC BY 4.0) - acidic-protein migration model
- Equation: Delta MW per residue (Da) = 276.5 x (fraction of D+E) - 31.33, valid for 11.4-51.1% D+E. Table 1 (10 acidic proteins, mostly yeast) saved as `derived/guan2015_acidic_proteins_table1.tsv`; the supplement PDF holds only primers. Non-human, so not in the merged table. Usable as a correction model.

## B. Found but not processed (open, small, or not human/mouse)
- Ahmad et al. 2005 Proteome Sci 3:6 (CC BY): human lymphoblastoid cells, 1D gel slices, 821 proteins. Supplement `raw/ahmad2005_proteomesci/1477-5956-3-6-S1.txt` (peptide hits per slice, from the PMC OA S3 bucket). Calibrating slices to MW would need the paper's figures. It is superseded by PUMBA, so it was not processed.
- Chen et al. 2022 J Proteome Res ("1DE-MS profiling"): rat cerebral cortex, 5,906 proteins. Rat only and not downloaded.
- PROTOMAP (Dix et al. 2008 Cell 134:679; Dix 2012 qP-PROTOMAP), Jurkat cells: the public browser https://www.scripps.edu/cgi-bin/cravatt/search_pmap.pl now returns 404. It was a dynamic CGI with no bulk file (an archived copy survives only as HTML at web.archive.org). The PMC supplement links are behind a proof-of-work bot wall, and the Cell supplement mmc files were not reachable. Not obtained. The Cell supplementary tables can be downloaded manually from the journal page and cover about 2,000 Jurkat proteins, mainly cleavage events.
- A SILAC PROTOMAP-like TRAIL study (MCP 2013, PMC3650350): it reports only cleavage calls, not apparent MW, so it is not useful.
- McWhite et al. 2024 Mol Syst Biol: native SEC/IEX co-fractionation, not SDS-PAGE. Not relevant.
- Rath et al. 2009 PNAS 106:1760 (detergent binding of TM hairpins): a handful of CFTR hairpin constructs, not per-protein proteome data. Not downloaded.
- Shirai et al. 2008 J Biol Chem 283:10745 ("mobilitome"): fission yeast, 93% of the proteome. More than 40% of proteins ran away from their calculated MW, mostly explained by hydrophobicity. Not in PMC, so the supplementary table was not downloaded. The JBC site (open access) can be used manually if a migration-anomaly model is wanted.

## C. UniProt structured fields (REST /configure/uniprotkb/result-fields, checked 2026-11-26)
- No structured field holds apparent or observed SDS-PAGE MW. Related fields: `mass` (sequence-calculated), `cc_mass_spectrometry` (intact masses measured by MALDI/ESI, not gel migration), and the cross-reference `xref_reproduction-2dpage` (a small 2-D gel database). The SWISS-2DPAGE cross-reference is no longer offered. The free-text search was already done in `../antibody_groundtruth` and is unusable.

## D. Vendor datasheets (observed MW exists per product page; no bulk access)
None of the vendors below offers a public downloadable catalogue (Excel/CSV), feed or API that includes observed MW. Nothing was scraped. Each vendor was checked with robots.txt, its terms, and at most one example page.
- Proteintech (ptglab.com): datasheets have "Calculated Molecular Weight" and "Observed Molecular Weight" plus a UniProt ID. Verified on one page (BCO2 14324-1-AP: calculated 66 kDa, observed 60-65 kDa). The product sitemap (sitemap-products-1/2.xml) lists 72,610 product URLs. About 21,800 are unconjugated antibodies (-AP, -Ig, -RR, -MR), for about 15,500 targets. robots.txt allows /products/ but disallows /support/distributor-resources/ (where distributor data files presumably live). The Terms of use (https://www.ptglab.com/terms-of-use/) say: "material and content ... includes ... product data ... Reproduction or use of the proprietary material without permission is prohibited." So automated bulk retrieval and reuse is NOT permitted without permission. Ask Proteintech (proteintech@ptglab.com) for a data export of catalogue number, UniProt, calculated MW and observed MW for research use. Distributors receive such files.
- Cell Signaling Technology: the "MW (kDa)" field is the observed band. The product sitemap lists about 16,400 antibody URLs (about 10,700 unconjugated). The website terms (https://www.cellsignal.com/legal/terms-and-conditions/website-terms-of-use) allow personal, non-commercial viewing only: "You may not reproduce ..., publish, ... create derivative works from ... any of the IP". Bulk use is not permitted without permission.
- Abcam (predicted vs observed band size): curl was blocked (connection refused or timed out). The website terms (https://www.abcam.com/en-us/legal/website-terms-of-use) have "Prohibition on Use" and "Permitted Use of Content" sections, which could not be read in full. Treat as not permitted. No bulk file.
- Thermo Fisher: robots.txt disallows /antibody/primary/query/ and search actions. The product sitemaps exist, but no bulk file with observed MW. Terms not confirmed.
- Novus / Bio-Techne: novusbio.com redirects to bio-techne.com. No bulk file found. Terms not confirmed.
- Boster, Affinity Biosciences (robots.txt disallows /download/ and /api/), ABclonal (robots.txt "Allow: /"): datasheets show calculated and observed MW. No bulk catalogue found, and the terms were not verified. Ask these vendors directly as well.
- Atlas Antibodies (HPA antibodies): datasheets show the predicted size only. The HPA XML (already in ../antibody_groundtruth) stores marker ladders, not band size.
- Third-party aggregators (CiteAb, Biocompare, Labome): commercial. CiteAb's terms explicitly forbid scraping.

## E. Antibody Registry (antibodyregistry.org)
- Content: 3,192,764 records (api/datainfo, last update 2026-11-25).
- Full dump: log in at https://www.antibodyregistry.org. The login is a free Keycloak account at accounts.antibodyregistry.org (realm "areg"), and ORCID login is supported. Then open https://www.antibodyregistry.org/download and click "Download as CSV" (it calls GET /api/antibodies/export, which redirects to /static/www/antibodies_export.csv and is regenerated within 24 h). Licence: CC0. Updated weekly. Cite "RRID:SCR_006397" with the download date.
- IMPORTANT, from the open-source backend (github.com/MetaCell/scicrunch-antibody-registry, applications/portal/deploy/values.yaml `export_query`): the public dump has only 6 columns: rrid, ab_name, catalog_num, cat_alt, vendor_name, proper_citation. It covers CURATED records only. It has NO applications field, NO target, NO UniProt and NO comments, so it CANNOT identify WB-validated antibodies on its own. Expected size: about 3 M rows, a few hundred MB CSV (not measured; the file was not accessed without login).
- All fields (applications, comments such as "Applications: WB, IHC, ELISA", uniprot_id, ab_target, target species) are exported only by GET /api/antibodies/export/admin (admins only). Options: (1) email abr-help@scicrunch.org and ask for the all-fields export for research use; (2) use the public paged API GET /api/antibodies?page=N&size=100 (about 32k requests; it returns comments with "Applications: WB"). Check the rate limits with the curators first; (3) use the SciCrunch Elasticsearch API (free scicrunch.org account and API key).
- No MW field of any kind. Example Proteintech record AB_2227901: comments "Applications: WB, IHC, ELISA", uniprotId null.

## Merged table
`observed_mw_merged.tsv` columns: uniprot_accession, gene_symbol, species, observed_mw_kda (median), observed_mw_range_kda (low-high across runs/fractions/spots), calculated_mw_kda (UniProt 2026 sequence mass; RefSeq isoform for ESBL; MaxQuant for PUMBA isoform accessions), ratio_observed_calculated, n_measurements, sample, source, source_id, evidence, licence, notes.
Counts (25,247 rows):
| species | source | rows | with UniProt |
|---|---|---|---|
| human | PUMBA (PXD026750) | 10,099 | 10,099 |
| human | SWISS-2DPAGE | 392 | 392 |
| mouse | PUMBA (NIH3T3) | 7,883 | 7,883 |
| mouse | ESBL mpkCCD | 6,702 | 5,961 |
| mouse | SWISS-2DPAGE | 171 | 171 |
Unique UniProt accessions (canonical) with an observed MW: human 10,151; mouse 8,872.
Multiple rows per protein (one per source) are intended. Choose PUMBA first, because it has the highest coverage and replication.

Repository copy: `observed_mw_merged.tsv` in this repository holds 24,684 rows, all rows of the table above except the 563 SWISS-2DPAGE rows, which may not be redistributed in modified form (section A3); it was made by `../make_subsets.py`. Step 67 uses only the ESBL rows and gives the same results with this copy. Steps 53b and 53c also use the SWISS-2DPAGE values. To restore them, download `ch2d19_2.dat` from https://ftp.expasy.org/databases/swiss-2dpage/ into `raw/swiss2dpage/` and run, from this folder: `python -I scripts/parse_swiss2dpage.py raw/swiss2dpage/ch2d19_2.dat derived/swiss2dpage_spots.tsv`, `python -I scripts/build_small_sources.py .` and `python -I scripts/merge_observed_mw.py .`. The other files these scripts read are in the repository: `raw/uniprot/uniprot_sprot_human_mouse_2026.tsv` (UniProt, CC BY 4.0), `raw/esbl_knepper_mpkCCD/*.xlsx` (ESBL/NHLBI, US Government work) and `derived/pumba_apparent_mw.tsv`. The rebuilt `observed_mw_merged.tsv` replaces the repository copy.
