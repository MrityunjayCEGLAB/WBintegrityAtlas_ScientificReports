# Outdated command-line material

These files are kept for reference only. The browser Explorer (`docs/explorer`) is the main tool, and `wb_check_claim.py` is its command-line equivalent.

- `README_commands.txt`: command summary of the first package (August 2026). The commands of `wb_integrity_atlas_full_report.py` and `wb_mw_auditability.py` are now described in the main `README.md`.
- `PACKAGE_MANIFEST.txt`: file list of the same first package. It does not include the revision analyses, the Explorer or `wb_check_claim.py`; the current contents are described in the main `README.md`.
- `wb_rank_sources.py`: exploratory ranking of proteins that could be the source of a band relabelled as a given protein, using the model of `revision_R1/16_source_ranking_model.py` (run from the repository root: `python outdated/wb_rank_sources.py GAPDH --top 20`). It is not part of the Explorer; the ranking model and its validation are in `revision_R1/results/16_source_ranking/`.
