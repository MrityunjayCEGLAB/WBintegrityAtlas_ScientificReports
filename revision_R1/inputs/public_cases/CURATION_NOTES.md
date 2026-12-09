# Curation notes: curated_pairs.tsv (2026-11-26)

`curated_pairs.tsv` replaces the row-level pairs in `cases_public_documented.tsv` (that file is unchanged).
Each row is one claimed->source protein pair per document. Every quote was taken from the downloaded raw
text (`raw/ori/*.txt`, `raw/epmc/PMC*.txt`); each quote, after whitespace normalisation, is an exact substring of its raw text (all 99).

## Counts
- Pairs: **99**. ORI: 52 rows from 5 respondent pages. PMC notices: 47 rows from 30 notices.
- Distinct documents (`document_id`, the leave-one-document-out unit): **35**.
- Both human symbols filled: **84**.
- By evidence_class:
  - cross_label_duplicate: 40
  - source_image_label: 30
  - label_corrected: 21
  - ambiguous_assignment: 8
- Earlier file: 81 cases. 60 of them map to curated rows (some split into several pairs). 21 were removed (list below). 32 pairs are new (`NEW-ORI-001..015`, `NEW-PMC-001..017`).

## Conventions
- **Direction.** For ORI wording such as "bands representing X ... to also represent / reused and relabeled ... to represent Y", X is the source label and Y is the claimed label.
- **Duplicates with no stated direction** ("are identical", "share a same source image", "appear similar") use `cross_label_duplicate`:
  - If a retracted paper is named, its label is the claimed one.
  - Otherwise claimed/source is alphabetical by the name as written (casefolded). Greek letters sort after Latin, so beta-actin is always the source.
  - If a notice gives a direction ("duplicate of", "duplicated from", "reused as", "reproduced in"), the row is `source_image_label`.
- **Pairs we did not list:**
  - same-protein pairs (for example p-TGF-beta to TGF-beta, beta-actin to beta-actin, CD44v6 to CD44s);
  - pairs where one side is not a protein: rRNA, treatment, construct, epitope tag (FLAG/HA/Myc/V5/GFP/S-tag), or an "unrelated experiment / different protein" that is not named;
  - immunohistochemistry relabels (not western blots).
- **Symbols.** These are HGNC human symbols. Mouse and rat proteins get the human orthologue. Choices worth noting:
  - Histone H4 -> H4C1.
  - Histone H3 -> H3C1 (variant not stated; H3.1 used as the representative).
  - alpha-tubulin -> TUBA1A (kept from the earlier file for consistency).
  - "Actin"/"actin" used as a loading control -> ACTB.
  - p44 -> MAPK3 (ERK1).
  - cyclin A -> CCNA2; cyclin E -> CCNE1.
  - VEGF -> VEGFA; P21 -> CDKN1A.
  - NO66 -> RIOX1; XAP-2 -> AIP; HOP -> STIP1; CXCR7 -> ACKR3.
- **Left blank because the name is ambiguous:**
  - Hsp90, AKT/p-AKT, JNK, p38/p-p38 (no isoform given);
  - TGF-beta/TGF-b with no number;
  - tubulin with no alpha/beta;
  - "Histone" with no type;
  - plant and bacterial proteins (CsPABP1/CsMAF1, FipA/FtsZ/FtsQ).
- **Quote length.** Two Zhang rows (CP-025, CP-026) have quotes of 75 and 74 words, over the 60-word limit. ORI lists five figure locations between the two labels, so no shorter contiguous span names both. These rows are flagged `QUOTE_LEN_EXCEPTION` in curator_note, and the checker allows only flagged rows to exceed 60 words.

## Corrected pairs (case in earlier file -> curated)
- **ORI-028** (Wang): direction reversed. It is now claimed Cyclin D1 (CCND1) <- source Hes-1 (HES1). A separate ORI bullet gives the reverse, Hes-1 <- Cyclin D1, which is added as NEW-ORI-002.
- **ORI-016** (Zhang): the earlier row crossed 6 labels. It is now 2 cross-label pairs: myogenin/NO66 (MYOG/RIOX1) and GAPDH/H3 (GAPDH/H3C1). GAL4/MHC was dropped: GAL4 is a yeast fusion/construct, and MHC isoform is not given.
- **ORI-012** (Eckert): the H4 symbol was blank and is now H4C1.
- **ORI-008, 009, 010** (Eckert), **ORI-017, 019-027** (Subbaramaiah), **ORI-036-039** (Martin): the earlier rows implied a direction. ORI only states that the bands are identical or share a source, so these are now `cross_label_duplicate` with alphabetical direction. Groups of three or more labels (ORI-036, ORI-037) were split into explicit pairs.
- **ORI-019, 020, 026**: Hsp90 changed from HSP90AA1 to blank.
- **ORI-007**: the earlier row also implied cyclin E <- cyclin E (row 6). Only cyclin A <- cyclin E is kept.
- **ORI-011**: kept as MEKK1 <- MEK6. The beta-actin control <- beta-actin control is same-protein and was not listed.
- **PMC-002**: AKT changed from AKT1 to blank.
- **PMC-009** (PMC12406468): the earlier row crossed "CDKN1A;WASL <- CDKN1A". It is now N-WASP <- P21 (WASL <- CDKN1A). From the same sentence we added N-WASP <- MMP-9 and MMP-9/P21 (cross_label_duplicate).
- **PMC-010**: TGF-b changed from TGFB1 to blank.
- **PMC-014**: TGF-beta changed from TGFB1 to blank. The source "Actin" is ACTB.
- **PMC-015**: the earlier row crossed all symbols and created the false TUBA1A <- ACTB pair. It is split into the two stated pairs: IGFBP-2 <- beta-actin (IGFBP2 <- ACTB) and Tubulin <- IGFBP-2 (blank <- IGFBP2).
- **PMC-016** (PMC12776634): direction reversed and class changed to `source_image_label`. The retracted 2017 paper's CXCR7 image was "reproduced in the 2019 article ... labeled as CXCR4", so it is now claimed CXCR4 <- source CXCR7 (ACKR3).
- **PMC-018**: Tubulin changed from TUBA1A to blank.
- **PMC-028**: tubulin changed from TUBB to blank.
- **PMC-036** (PMC12965302): it is now 4 `ambiguous_assignment` rows: {MYDGF, GAPDH} x {MAP4K4, VEGFR2/KDR}.
- **PMC-005, 007, 008, 030**: now `cross_label_duplicate`, with the claimed label taken from the retracted paper.
- **PMC-032, 034** (Mycobacterium): kept as cross_label_duplicate with blank symbols.
- **PMC-001**: the downloaded text reads "βIPKC" (superscript probably lost; the title says βIIPKC). Symbol is PRKCB either way.

## Removed cases (no curated row)
| Earlier case | Reason |
|---|---|
| ORI-001 | source is "different proteins" with no name |
| ORI-004 | source is "different proteins" with no name |
| ORI-005 | claimed label is the construct TAM67-FLAG |
| ORI-013 | p21 <- p21 (same protein, different treatment) |
| ORI-018 | 18S rRNA is not a protein |
| ORI-040 | Ke: same protein (p-ERK), treatment relabel |
| ORI-041 | Leong: source panels (rAAV-vector/GFP) give no protein |
| ORI-042 | Leong: beta-actin <- beta-actin (tissue relabel) |
| ORI-043 | Andrade: composite; no proteins named |
| ORI-044 | Chang: proteins not enumerated |
| ORI-045 | Fernandez: proteins not enumerated |
| PMC-004 (PMC12077965 Fig 2b) | other proteins not named |
| PMC-006 (PMC12077969) | other proteins not named |
| PMC-019 (PMC13325930) | "a different protein" not named |
| PMC-020 (PMC13617355), PMC-021 (PMC13594974) | proteins not named |
| PMC-022 (PMC13624521) | tag/fusion labels only (MBP/GST vs myc/GFP) on the same proteins |
| PMC-023 (PMC13735037) | CD44v6/CD44s: same gene |
| PMC-026 (PMC5797074) | alpha-Myc/alpha-HA are epitope tags |
| PMC-029 (PMC7266331) | the original (wrong) label of the Fig 3C control is not stated |
| PMC-033 (PMC8870568) | "anti-S" is an S-tag antibody, not a protein |

## Added pairs (not in the earlier file)
| pair_id | case_id | document | claimed <- source (symbols) | class |
|---|---|---|---|---|
| CP-001 | NEW-ORI-001 | wang-zhiwei | Notch-1 <- Bcl-X L (NOTCH1 <- BCL2L1) | source_image_label |
| CP-003 | NEW-ORI-002 | wang-zhiwei | Hes-1 <- Cyclin D1 (HES1 <- CCND1) | source_image_label |
| CP-005 | NEW-ORI-003 | wang-zhiwei | Hes-1 <- Bcl-X L (HES1 <- BCL2L1) | ambiguous_assignment |
| CP-006 | NEW-ORI-004 | wang-zhiwei | Cyclin D1 <- Bcl-X L (CCND1 <- BCL2L1) | ambiguous_assignment |
| CP-009 | NEW-ORI-005 | wang-zhiwei | uPAR <- Hes-1 (PLAUR <- HES1) | source_image_label |
| CP-037 | NEW-ORI-006 | subbaramaiah-kotha | 15-PGDH / beta-Actin (HPGD / ACTB) | cross_label_duplicate |
| CP-038 | NEW-ORI-007 | subbaramaiah-kotha | Snail / beta-Actin (SNAI1 / ACTB) | cross_label_duplicate |
| CP-039 | NEW-ORI-008 | subbaramaiah-kotha | 15-PGDH / Snail (HPGD / SNAI1) | cross_label_duplicate |
| CP-040 | NEW-ORI-009 | subbaramaiah-kotha | CYP1A1 / CYP1B1 | cross_label_duplicate |
| CP-044 | NEW-ORI-010 | martin-sarah-elizabeth | HNRNPC / beta-actin | cross_label_duplicate |
| CP-045 | NEW-ORI-011 | martin-sarah-elizabeth | METTL3 / beta-actin | cross_label_duplicate |
| CP-046 | NEW-ORI-012 | martin-sarah-elizabeth | FTO / beta-Actin ("identical") | cross_label_duplicate |
| CP-047 | NEW-ORI-013 | martin-sarah-elizabeth | FTO / SND1 | cross_label_duplicate |
| CP-048 | NEW-ORI-014 | martin-sarah-elizabeth | HNRNPC / SND1 | cross_label_duplicate |
| CP-049 | NEW-ORI-015 | martin-sarah-elizabeth | METTL3 / SND1 | cross_label_duplicate |
| CP-060 | NEW-PMC-001 | PMC12406468 | N-WASP <- MMP-9 (WASL <- MMP9) | source_image_label |
| CP-061 | NEW-PMC-002 | PMC12406468 | MMP-9 / P21 (MMP9 / CDKN1A) | cross_label_duplicate |
| CP-063 | NEW-PMC-003 | PMC12406468 | B-actin <- SOCS-3 (ACTB <- SOCS3) | source_image_label |
| CP-064 | NEW-PMC-004 | PMC12406468 | Rho A <- cMyc (RHOA <- MYC) | source_image_label |
| CP-067 | NEW-PMC-005 | PMC12581385 | TGF-beta1 <- Bcl2 (TGFB1 <- BCL2) | source_image_label |
| CP-069 | NEW-PMC-006 | PMC12581385 | N-WASP <- MMP-9 (WASL <- MMP9) | source_image_label |
| CP-089 | NEW-PMC-007 | PMC11950638 | JNK <- p-p38 (both blank) | label_corrected |
| CP-090 | NEW-PMC-008 | PMC12381208 | TS <- p53 (TYMS <- TP53) | label_corrected |
| CP-091 | NEW-PMC-009 | PMC12757793 | GAPDH <- CD274 | label_corrected |
| CP-092 | NEW-PMC-010 | PMC4556009 | TREM2 <- TMEM140 | label_corrected |
| CP-093 | NEW-PMC-011 | PMC8989188 | E-cad <- p-AKT (CDH1 <- blank) | label_corrected |
| CP-094 | NEW-PMC-012 | PMC10066298 | P-p47 phox <- Iba-1 (NCF1 <- AIF1) | label_corrected |
| CP-095 | NEW-PMC-013 | PMC6800259 | GAPD <- tubulin (GAPDH <- TUBA1A; legend says alpha-tubulin) | label_corrected |
| CP-096 | NEW-PMC-014 | PMC6527306 | actin / CXCR4 (ACTB / CXCR4) | cross_label_duplicate |
| CP-097 | NEW-PMC-015 | PMC6527306 | CXCR4 / SDF-1 (CXCR4 / CXCL12) | cross_label_duplicate |
| CP-098 | NEW-PMC-016 | PMC4552999 | NDRG2 <- beta-actin | ambiguous_assignment |
| CP-099 | NEW-PMC-017 | PMC4552999 | beta-actin <- NDRG2 | ambiguous_assignment |

## Sources read but not used
- **Dannenberg ORI page**: its findings match Subbaramaiah's word for word (same papers). Counted once, under subbaramaiah-kotha.
- **Sun Hui-Bin ORI page**: repeats Leong. Leong's protein-to-protein relabels (MMP-13 -> p21 etc.) are immunohistochemistry, not western blots.
- **Spirli and Ke**: only same-protein lane duplications. The other ORI pages have no western-blot relabels.
- **Wang**:
  - "same loading controls assay blots" of the EMSA figures were also used "to represent β-actin", but the source label is not a named protein;
  - the Rb EMSA controls are same-protein.
- **Martin**: the YTHDF2 "Western blot 2" shares a source image with METTL3 (~53 kDa), HNRNPC (26 kDa) and SND1 (82-125 kDa) bands. These are different MW regions of a shared background image, and the quote would run over 60 words. Not listed.
- **Subbaramaiah S2**: the IB AcK (acetyl-lysine) / IB HSP90 duplicate is not protein-to-protein.
- **PMC notices that were screened out**:

  | Notice | Reason |
  |---|---|
  | PMC12692595 | Flag -> TNPO3; the claimed side is a tag |
  | PMC12210054 | GFP input <- GSK3 blot; tag |
  | PMC11852851 | V5/HA tags |
  | PMC12071321 | p-ERK/ERK swap; same protein |
  | PMC4528348 | S307/T308-AKT; same protein |
  | PMC11537886 | graph-label typo |
  | PMC8920289 | GAPDH duplicate; same protein |
  | PMC10538782 | S3 Fig labels not given |
  | PMC13541272 | COX IV vs another article; other label not given |
  | PMC6469791 | IHC insets |
  | PMC6789164 | anti-GSH / anti-His |
  | PMC12422729 | true identity not given |

- **Noteworthy but outside the four classes**: PMC13587023 (expression of concern) and PMC13782952 (retraction) report that the "p21" antibody used (sc-136020) is specific for p21-ARC (ARPC3), not p21Cip1 (CDKN1A). This is a band labelled CDKN1A that may really be ARPC3, with similar MW. It is an antibody-specificity concern with the true identity not established, so it is not in the TSV.

## Caveats for analysis
- **Repeated image events across documents.** N-WASP <- P21 and N-WASP <- MMP-9 come from the same image reuse and appear in both PMC12406468 and PMC12581385. Under leave-one-document-out CV they fall in different folds; dedupe or group them if independence matters.
- **ORI pages hold many rows.** Each ORI page lists findings across several papers: Wang 13 rows, Martin 12, Subbaramaiah 14, Eckert 9, Zhang 4.
- **Martin pairs are weak.** ORI says "share a same source image" (except FTO/beta-actin, "identical"), and the labelled proteins differ widely in MW.
- **PMC4552999 (NDRG2/beta-actin).** The notice says both band labels were wrong but does not state a swap.
- **PMC8989188.** The blots were also replaced, but the notice states the E-cad panel's correct label is p-AKT.
- The candidate pool is still limited to the 429 previously downloaded notices. No new downloads were made.
