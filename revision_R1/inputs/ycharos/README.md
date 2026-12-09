# YCharOS knockout-validated western-blot table

**Main file:** `ycharos_wb_antibodies.tsv`. It has one row per antibody per target. Built 2026-11-27. Sources and licences are listed in `SOURCES.md`.

## What the data are
YCharOS (Ayoubi et al., eLife 2023, doi:10.7554/eLife.91645, plus later reports) tests commercial antibodies side by side on western blots (WB) of parental and isogenic knockout (KO) lysates or culture media. A few targets use siRNA knockdown (KD) instead of KO.

**Important:** neither the eLife paper's supplementary files nor the per-target reports give a per-antibody WB verdict in machine-readable form or in text. The reports state only the predicted band size; the verdict exists only in the WB figure images. The one exception is C9orf72 (eLife 2019 Supplementary file 1), which gives author scores from +++ to -.

`wb_outcome`, `detected_target_band_kda` and the band columns therefore come from an AI-assisted visual read of the published figures (`wb_outcome_basis` says so on every row). They are **not** YCharOS-stated calls. Treat them as a curated derivative of the YCharOS data and spot-check them before quoting individual antibodies.

## Columns
| Column | Content |
|---|---|
| target_gene, uniprot_accession | Target gene (HGNC) and UniProt accession |
| uniprot_canonical_mass_kda | Canonical mass from UniProt REST (convenience field, not from YCharOS) |
| predicted_mw_kda, predicted_mw_text | Predicted band size as stated in the report, with the verbatim text |
| antibody_id, vendor, clonality, rrid, lot | Antibody details; clonality is polyclonal, monoclonal or recombinant |
| wb_outcome | One of: `specific / successful`; `non-specific: detects target plus other bands` (YCharOS "specific, non-selective": target band lost in KO plus bands not lost in KO); `failed / does not detect target` (no KO-sensitive band); `not tested by WB (no WB panel)` |
| detected_target_band_kda | The KO-sensitive band, estimated from the ladder on the panel (approximate) |
| nonspecific_bands_kda | Every band other than the target band |
| other_bands_detail | The same bands as MW:status, where status is `both` (WT and KO), `wt_only` or `ko_only` |
| nonspecific_band_also_in_KO | `yes`: every extra band is present in KO. `no`: every extra band is WT-only, e.g. isoforms or fragments. `mixed`: some of each. `NA`: no extra bands |
| visual_confidence | high, medium or low |
| wb_figure | Image file and panel position |
| source, source_type | Zenodo or F1000Research DOI, plus the eLife 2023 listing where it applies |
| antibody_record_quality | `curated`, `parsed from structured table`, or `auto-parsed from PDF text table, NOT verified` |
| notes | Visual notes, author scores, and band statements from the report text |

## Coverage (`work/coverage.json`)
| Set | Targets | Antibodies | wb_outcome filled | predicted MW filled | any non-target band MW | band also in KO (yes/mixed) |
|---|---|---|---|---|---|---|
| eLife 2023 targets | 65 | 619 | 619 (65 targets) | 603 | 362 | 332 |
| Later targets | 99 | 1038 | 380 (34 targets) | 1032 | 263 | 219 |
| All | 164 | 1657 | 999 (99 targets) | 1635 | 625 | 551 |

**eLife 2023 set, by outcome:** 284 successful (45.9%), 201 non-specific (32.5%), 133 failed (21.5%), 1 with no WB panel. The paper's own aggregate for the 578 antibodies recommended for WB was 44%, 35% and 21%.

**Why 619 and not 614:** the current report tables list 16 antibodies for PFN1 (eLife: 15), 16 for PRKN (13) and 16 for C9orf72 (15), but 4 for SLC29A1 (5).

**C9orf72:** has no predicted size stated (the 16 rows without a predicted MW). Use `uniprot_canonical_mass_kda` for it.

**Later targets without visual curation:** 65 targets that have only Zenodo reports. Their antibody lists were auto-parsed from PDF text and are unverified. To curate them later, render their figure pages with `scripts/09b_render_figure_pages_all.py` (which makes a contact sheet for each report) and follow `work/curation/BRIEF.md`.

## Caveats
- **Visual curation is approximate.**
  - Band sizes are read against ladder marks and are often given as `~`.
  - The rule for faint bands was not perfectly uniform across the 12 curation batches. 38 antibodies called successful still list a faint `both` band in other_bands; re-classify these if a stricter rule is wanted.
  - A `ko_only` band does not count as non-specific.
  - 66 rows are low confidence and 195 medium.
- **Secreted targets** (e.g. APOE, CSF1, MDK, SFRP1, SERPINA1, MMP7) were read from the culture-medium blot. The lysate result is in `notes`.
- **Report versions:** eLife targets use the Zenodo record version cited in eLife Figure 1—source data 1. A matching F1000Research DOI is added to `source` where one exists, but its antibody set may differ slightly. Later targets use the F1000 article where available, otherwise the Zenodo record linked on ycharos.com/data. Newer Zenodo versions exist for a few, e.g. NR4A2, OGA and PARP1.
- **Not included:** TP53 (67 MB PDF; download failed) and MAPT (PDF not converted). Rab4A has no report file. RAB8A's table could not be parsed.
- **Errors printed in the reports** (e.g. figure label vs table catalogue numbers, duplicated RRIDs) are recorded in `notes`.

## Layout and how to rebuild
- `scripts/`: 01–04b download, 05–07 parse, 08–09b extract figures, 10 build curation packets, 11 UniProt lookup, 12 assemble. Run the scripts with `python3 -I`.
- `work/curation/*.tsv`: raw visual-curation output, one file per batch. `work/curation/crops/` holds the zoom crops used.
- `raw/`: downloaded sources. These are report PDFs, XML, JSON and figure JPG/GIF files only; no TIFF archives were downloaded.
