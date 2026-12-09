# Sources probed for antibody WB ground truth (accessed 2026-11-25/26)

## Used

### Human Protein Atlas v26 XML (SUCCESS, main source)
- URL: https://www.proteinatlas.org/download/proteinatlas.xml.gz (715,522,246 bytes; Last-Modified 2026-11-20). Downloaded with 10 parallel HTTP range requests (server throttled single streams to ~50 KB/s), reassembled, parsed with iterparse.
- Also downloaded https://www.proteinatlas.org/download/proteinatlas.tsv.zip (7.2 MB; 20,162 genes): has antibody IDs and RRIDs but NO western-blot or kDa column.
- License: CC BY 4.0 (https://www.proteinatlas.org/about/licence). robots.txt only disallows staining images.
- Parsed: 20,162 gene entries; 12,461 antibody-level WB records (one per antibody) over 9,111 gene rows (gene x UniProt) (gene x UniProt) with >=1 WB blot. Verification values: supported 6,880, uncertain 5,360, enhanced 221 antibody records. Gene rows with >=1 antibody 'supported' or 'enhanced': 5,679.
- LIMITATION: HPA's WB verification is "band at predicted size (+/-20%)" - judged against the SEQUENCE-predicted size. The XML stores only marker-ladder weights per blot, NOT an observed band kDa. So it is not an observed-MW source and is partly circular for the MW question. HPA WB is run on a fixed panel (RT-4, U-251MG, plasma, liver, tonsil), human only.
- Mouse: not covered.

### YCharOS gene list (PARTIAL)
- https://ycharos.com/data (89 KB HTML, robots.txt permits); lists 162 genes with links to Zenodo datasets (CC BY 4.0, https://zenodo.org/communities/ycharos) or F1000Research reports. 162 gene rows are in the TSV with n_antibodies_with_WB = NA: every YCharOS study tests antibodies by WB (KO vs WT lysate), but per-antibody outcomes are only in figures/PDF text and Zenodo raw TIFF images (73 Zenodo records via API, hundreds of MB each; not downloaded). Per-antibody pass/fail NOT parsed.

### UniProt 2026_04 reviewed human (20,429) and mouse (17,285) entries (SUCCESS)
- REST stream https://rest.uniprot.org/uniprotkb/stream?query=(reviewed:true) AND (organism_id:9606|10090)&format=tsv with Mass and all CC comment fields. License CC BY 4.0.
- Targeted query cc_miscellaneous:"apparent molecular" reviewed: 2 entries total (1 human SP100, 0 mouse); "SDS-PAGE" 4; "migrates" 2; "kDa" in Miscellaneous 616 hits (mostly complexes/fragments).
- observed_mw_from_text.tsv: regex over all comment fields. 422 sentence rows / 324 entries (human 181, mouse 143). Tier `strict_gel_keyword` (apparent/migrates/SDS-PAGE/western/band/gel etc. + kDa): only 23 rows/23 entries. Tier `loose_kda_mention` (399 rows) are kDa mentions of forms/fragments/precursors, NOT necessarily gel-observed full-length mass; manual review needed. theoretical_kda = UniProt sequence Mass/1000. Conclusion: UniProt free text is not a usable bulk source of observed MW (<0.1% of entries).
- UniProt cross-refs (human reviewed counts): Antibodypedia 18,645; HPA 19,211; CPTC 406; ABCD 1,581. These indicate antibody existence only, no WB flag; not used.

## Tried, not usable as bulk
- Antibody Registry (https://www.antibodyregistry.org): 3,192,762 records, metadata CC0, has `applications`/`comments` ("Applications: WB") and uniprotId per record. Full dump (/api/antibodies/export) requires login (303 redirect to OAuth) - not accessible. Public paged API works (100 records/page) but full crawl would be ~32k requests; not done (no aggressive scraping). Filter by uniprotId is ignored. Only 2 sample calls (kept in scratch only); NOT used in the TSV. Recommended: log in and download the dump, then filter applications for WB.
- Antibodypedia (antibodypedia.com): no bulk download/public API found; single gene URL guess returned 404. Not used.
- CiteAb, DSHB, Abcam, Thermo, CST, Proteintech: no bulk downloads/APIs accessed; no vendor pages scraped.
- Zenodo API https://zenodo.org/api/records?q=YCharOS: metadata only (73 records); files are images.

## Output files (this directory)
- wb_validated_antibody_targets.tsv: 9,273 rows = 9,111 HPA (human) + 162 YCharOS. Extra columns beyond the requested: n_antibodies_wb_tested, wb_verification_statuses, supported_antibody_ids. n_antibodies_with_WB for HPA = antibodies with verification supported/enhanced (0 where only 'uncertain': 3,432 rows). 169 HPA rows lack UniProt in XML; YCharOS accession mapped from UniProt primary gene name (1 unmapped).
- observed_mw_from_text.tsv: 422 rows (see above).
