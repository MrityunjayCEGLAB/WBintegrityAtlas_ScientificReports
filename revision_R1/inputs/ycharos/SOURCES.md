# Sources: YCharOS knockout-validated western-blot data

All sources were retrieved on 2026-11-26 or 2026-11-27 (IST). All are open access under CC BY 4.0, except the ycharos.com web page, which was used only as an index of report DOIs.

## Primary study
- Ayoubi R, et al. *Scaling of an antibody validation procedure enables quantification of antibody performance in major research applications.* eLife 2023;12:RP91645. doi:10.7554/eLife.91645. Licence: CC BY 4.0.
  - Article metadata (JSON): https://api.elifesciences.org/articles/91645 → `raw/elife_91645_api.json`
  - Figure 1—source data 1 (the 65 targets, with gene, UniProt, number of antibodies and the Zenodo report DOI for each): https://cdn.elifesciences.org/articles/91645/elife-91645-fig1-data1-v2.xlsx → `raw/`
  - Figure 2—source data 1 (Antibody Registry counts per human protein; not used for the table): https://cdn.elifesciences.org/articles/91645/elife-91645-fig2-data1-v2.xlsx → `raw/`
  - The eLife paper has no per-antibody WB, IP or IF calls in any supplementary or source-data file. Its data-availability statement points to the per-target Zenodo reports.
  - WB category definitions are taken from Figure 1—figure supplement 1A: successful; specific, non-selective (detects target plus bands not lost in the KO); non-successful. Reference aggregate from the paper: of 578 antibodies recommended for WB, 44% were successful, 35% specific but non-selective and 21% failed.
- C9ORF72, the 65th target, was published separately: Laflamme C, et al. eLife 2019;8:e48363. doi:10.7554/eLife.48363. Licence: CC BY 4.0.
  - Metadata: https://api.elifesciences.org/articles/48363
  - Figure 2 (immunoblot) via IIIF: https://iiif.elifesciences.org/lax/48363%2Felife-48363-fig2-v2.tif/full/2000,/0/default.jpg
  - Supplementary file 1 (16 antibodies, with the authors' WB/IF/IP scores): https://cdn.elifesciences.org/articles/48363/elife-48363-supp1-v2.docx → converted to `work/c9orf72_supp1.tsv`

## Per-target YCharOS reports
- **Zenodo**, YCharOS community (https://zenodo.org/communities/ycharos). Licence: CC BY 4.0 for every record listed.
  - Community listing via `https://zenodo.org/api/communities/ycharos/records`: 271 records → `raw/zenodo_meta/community_records.tsv`
  - Record metadata: `https://zenodo.org/api/records/{id}`
  - Only report PDFs were downloaded. No TIFF or ZIP image archives were fetched.
  - `raw/zenodo_meta/elife_cited_recids.txt`: the 64 record versions cited in eLife Figure 1—source data 1.
  - `raw/zenodo_meta/later_zenodo_recids.txt`: 72 records linked from ycharos.com/data for later targets.
  - The TP53 report (zenodo.23603690, 67 MB) failed to download after repeated truncated transfers and is not included. The MAPT report (zenodo.22146017) has no text file, so its antibody table was not parsed.
- **F1000Research** "Antibody Characterization" articles (YCharOS gateway: https://f1000research.com/ycharos). Licence: CC BY 4.0.
  - Found with Europe PMC REST search (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`). Queries: `JOURNAL:"F1000Res" AND AUTH:"Laflamme C"`, `JOURNAL:"F1000Res" AND "YCharOS"`, `AUTH:"Laflamme C" AND "knockout" AND "western blot"`, `TITLE:"selecting high performing antibodies"`, `AUTH:"Laflamme C" AND TITLE:"antibodies"` and `JOURNAL:"F1000Res" AND TITLE:"antibody characterization"`; hits are in `raw/epmc/`.
  - Europe PMC `fullTextXML` timed out, so full-text JATS XML came from NCBI efetch (`raw/epmc_xml/`).
  - The authoritative copy used is the publisher JATS XML, downloaded by resolving each DOI and fetching `https://f1000research.com/articles/{vol}-{page}/v{n}/xml` (`raw/f1000_direct/`, 56 articles). These files include direct figure URLs (f1000research-files.f1000.com).
- **ycharos.com/data**: the gene-to-report index, saved 2026-11-26 as `raw/ycharos_data_page_2026-11-26.html`. It lists 162 genes.

## Other
- Related papers checked for per-antibody calls; none had them in machine-readable form:
  - eLife 2026 doi:10.7554/eLife.111349 (ALS toolbox). Supplementary file 1 lists the 303 antibodies tested, with no performance column.
  - F1000Research 2023 doi:10.12688/f1000research.141719.1 ("Lessons learned"). It states that no data are associated with the article.
- UniProt REST (https://rest.uniprot.org) supplied each target's accession and canonical mass (`work/uniprot_lookup.tsv`). Licence: CC BY 4.0.
