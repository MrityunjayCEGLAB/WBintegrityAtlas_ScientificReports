# What changed in revision R1 (Scientific Reports)

This file lists, folder by folder, every file that the revision added to or changed in the repository as it was first released. Paths are relative to the repository root.

## Unchanged

- **Released tool code:** `wb_integrity_atlas_full_report.py`, `wb_integrity_atlas_externalized.py` and `wb_mw_auditability.py` compute exactly as in the first release; only docstrings, comments and messages were edited, and the case-mapping figure of `wb_mw_auditability.py` shows only the examples documented for the group of organisms of each proteome and has no figure number in its title. Run again on the released inputs, all three reproduce every atlas table byte for byte.
- **Inputs and outputs:**
  - the human proteome `UP000005640_9606.fasta` and the other proteomes in `datasets_used/`;
  - the released configuration files in `configs/` (the defaults);
  - all atlas tables and figures in `human_wb_atlas/`, `datasets_used/*_wb_atlas/`, `demo_full_output/` and `reference_full_output/`.

  The exceptions are `reported_malpractice_bins.csv`, the PDF reports (their documented-case tables) and the case-mapping figures (see below).
- **Other root files:** `LICENSE` and `demo_human_subset.fasta`. The command summary and file list of the first release (`README_commands.txt`, `PACKAGE_MANIFEST.txt`) are unchanged but were moved to `outdated/` (see below).

## Repository root

| File | Status | What it is |
|---|---|---|
| `wb_check_claim.py` | new | Command-line evidence profile for one claimed band. It reports where the protein sits by gel and theoretical mass, mass crowding, sample expression (RNA, neural expected-expression check, optional ProCan protein check), antibody evidence, known forms of the protein and what to ask the authors for. |
| `outdated/` | new | Superseded command-line material, kept for reference: `README_commands.txt` and `PACKAGE_MANIFEST.txt` of the first release, and `wb_rank_sources.py` (new in the revision: exploratory ranking of the proteins most likely to be the true source of a band relabelled as the claimed protein, using the model of step 16; not part of the Explorer). `outdated/README.md` describes each file. |
| `REVISION_R1_CHANGES.md` | new | This file. |
| `README.md` | changed | The original sections are kept. Changes: the clone URL was fixed; the repository structure was updated; a "Revision R1 additions" section was added (Explorer, the score as implemented, reproduction commands, the sample check, gel masses, evidence profile, alternative configuration files, verification of the configuration and case files, data sources with MD5 checksums); and figures and Explorer screenshots were added. |
| `requirements.txt` | changed | Adds the packages used by the revision analyses (SciPy, openpyxl, scikit-learn, Biopython, statsmodels; optional PyTorch and fair-esm for the neural-network steps). |
| `.github/workflows/pages.yml` | new | Publishes `docs/` (the Explorer) with GitHub Pages. |
| `.gitignore` | new | Keeps Python caches, editor lock files and the uncompressed isoform FASTA files written by step 04 out of the repository. |
| `__pycache__/` | removed | A Python cache file that had been uploaded by mistake. |

## `configs/`

| File | Status | What it is |
|---|---|---|
| `drosophila_marker_genes.tsv`, `drosophila_signaling_prefixes.tsv`, `drosophila_family_patterns.tsv`, `yeast_marker_genes.tsv`, `yeast_signaling_prefixes.tsv`, `yeast_family_patterns.tsv` | new | The fruit fly and yeast configuration files used for the submitted analyses. They are byte-identical to the files of the original run and were missing from the first release. |
| `human_family_patterns_wordboundary.tsv` | new | Alternative family patterns with word boundaries. The released patterns also match fragments such as "actin" in "interacting". |
| `human_marker_genes_extended.tsv`, `human_signaling_prefixes_extended.tsv` | new | Alternative lists that add the genes named in the original Methods text (ACTG1; KRAS, HRAS, NRAS, EGFR, ERBB, CTNNB, MYC, RAC). |

The released files stay the defaults. Every entry was checked against the six proteomes (see the README section "Verification of the configuration and documented-case files").

## `malpractice/`

| File | Status | What it is |
|---|---|---|
| `drosophila_reported_malpractice_cases.tsv`, `drosophila_malpractice_papers.tsv`, `yeast_reported_malpractice_cases.tsv`, `yeast_malpractice_papers.tsv` | new | The fruit fly and yeast documented-case files used for the submitted analyses (missing from the first release; the fruit fly case file and the yeast papers file were then corrected, see the next row). |
| `reported_wb_malpractice_cases_master.tsv`, `human_/mouse_/cow_/chicken_reported_malpractice_cases.tsv`, `human_/mouse_/cow_/chicken_malpractice_papers.tsv`, `drosophila_reported_malpractice_cases.tsv`, `yeast_malpractice_papers.tsv` | corrected | Each row was checked against its source. Titles, sample descriptions, source links, issue wording and approximate masses were corrected (for example, the Cancer Gene Therapy retraction concerns oral squamous cell carcinoma, and p38δ is 42.1 kDa). Case identifiers are unchanged. |

## Atlas output folders

| File | Status | What it is |
|---|---|---|
| `reported_malpractice_bins.csv` in `human_wb_atlas/`, `demo_full_output/`, `reference_full_output/`, `datasets_used/{mouse,cow,chicken,drosophila}_wb_atlas/` | regenerated | Rebuilt from the case files checked against their sources, with the released function `attach_malpractice_bins()`; the files for yeast are unchanged. |
| `western_blot_integrity_atlas_full_report_with_plots.pdf` and `western_blot_integrity_atlas_report.pdf` in the same folders and in `datasets_used/{yeast,mouse_swissprot_only}_wb_atlas/` | regenerated | Produced by `wb_integrity_atlas_full_report.py` from the same inputs; only the documented-case table differs from the first release (the human report is Additional file 5). |
| `datasets_used/*_wb_atlas/mw_auditability_analysis/Case_Mapping/` | regenerated | Each proteome shows only the examples documented for its group of organisms (vertebrates, fruit fly, yeast); the yeast Rtn1 point is labelled Rtn1 because it is drawn at the mass of the untagged protein. All other auditability outputs are unchanged. |
| `datasets_used/mouse_UP000000589_10090_swissprot_only.fasta`, `datasets_used/mouse_swissprot_only_wb_atlas/` | new | Mouse atlas built from reviewed (Swiss-Prot) entries only, with the released code (Reviewer 1). |

## `docs/`

| File | Status | What it is |
|---|---|---|
| `docs/explorer/` (`index.html`, `app.js`, `style.css`, `serve.py`, `README.md`, `EXPLORER_USER_GUIDE.md`, `test_explorer.js`, `data/`) | new | The WB-IntegrityAtlas Explorer: a browser-only interface with five tabs. |
| `docs/index.html`, `docs/.nojekyll` | new | Entry page for GitHub Pages, which redirects to the Explorer. |
| `docs/images/framework_overview.png`, `reviewer_workflow.png` | new | Schematic overview of the framework and of the reviewer workflow, shown in the README. |
| `docs/images/explorer_protein_view.png`, `explorer_band_check.png`, `explorer_sample_check.png` | new | Explorer screenshots shown in the README. |
| `docs/images/explorer_ladder_tool.png`, `explorer_claim_PKM.png`, `explorer_claim_GAPDH.png` | new | The ladder tool on an uncropped blot (image 09 of `revision_R1/public_data/ladder_test/`) and the band tested against two claimed proteins; shown in the README and the user guide. |

The full user guide is `docs/explorer/EXPLORER_USER_GUIDE.md`. The Explorer's five tabs:
- **Look up a protein:** with its evidence profile.
- **Check a band:** with a ladder tool (typed positions or clicks on a blot image; point-to-point calibration).
- **Sample check:** for a cell line.
- **Neighbourhoods.**
- **About & limitations.**

It covers six species plus mouse Swiss-Prot-only, and defaults to gel (apparent) masses for human. `node docs/explorer/test_explorer.js` checks its calculations against the Python reference values.

## `revision_R1/` (new)

All analyses of the revision. Each script has a docstring, and `revision_R1/README_REVISION.md` gives the run order and the reviewer comment that each analysis answers.

- **Scripts** (`01_` to `72_`, plus the helpers `common.py`, `wbr_engine.py`, `wbr_pipeline.py`, `contextual.py` and `fastgauss.py`) cover:
  - sensitivity analyses, annotation contribution and negative controls;
  - Swiss-Prot-only, isoform and processed-mass versions of the atlas, and tissue, compartment and antibody pools;
  - documented relabelling pairs and the source-ranking model;
  - the 230 documented erroneous claims (S. David), the claim model, the neural expected-expression check and the Cellosaurus genetic check;
  - gel masses (PUMBA) and their prediction (gradient boosting with ESM-2);
  - knockout-validated antibodies (YCharOS), ENCODE, the Protein Capture Reagents Program and AbMiner;
  - antibody availability and evidence tiers, including the full Antibody Registry export;
  - missing proteins, shared antigen and epitope sequences, and cell-line problems;
  - detected isoforms, modifications and cleavage fragments;
  - other species and the gel-mass transfer to mouse;
  - verification of the configuration and documented-case files;
  - validation of the Explorer's ladder tool on 14 openly licensed blots (images, measured positions and sources in `public_data/ladder_test/`).

  The released tool functions are imported unchanged, so the revision numbers come from the same code.
- **`revision_R1/results/`:** the output tables, logs and supplementary figures of each step.
- **`revision_R1/inputs/`:** the external data read by the scripts, under the names used in the code, so that the analyses can be rerun from the repository alone (`common.py` switches to the repository layout when the authors' folder is absent). `inputs/SOURCES.md` lists every input with its source, release, download date, size and MD5 of the original file, licence, the steps that use it, and whether the repository holds the full file, a reduced copy or nothing (with download instructions). Files above GitHub's 100 MB limit are held as reduced copies with every row and column the scripts read (`inputs/make_subsets.py`); the complete Antibody Registry export (CC0, 409 MB) is held xz-compressed (41.7 MB) and step 57 reads it directly. Files whose licences do not allow redistribution (for example publisher supplementary tables, SWISS-2DPAGE, TopFIND, the Human Proteoform Atlas) are documented but not held.
- **`revision_R1/public_data/ladder_test/`:** images, measured positions and sources of the ladder-tool validation.

The scripts that assembled the manuscript and its supplementary documents, drew its figures or checked the documents are not part of the repository.
