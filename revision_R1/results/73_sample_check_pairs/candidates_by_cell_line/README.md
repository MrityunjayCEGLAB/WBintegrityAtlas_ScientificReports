# Candidate proteins for each cell line (sample check)

One folder per Human Protein Atlas cell line (1,206 lines). Each folder holds:

| File | Content |
|---|---|
| `<line>_RNA_only.tsv` | proteins flagged by the expression checks alone (implausibility score ≥ 0.72 or observed/expected RNA ratio < 0.46) |
| `<line>_RNA_and_genetic.tsv` | the same proteins plus those with a biallelic truncating variant or deletion of the gene recorded in Cellosaurus for the line, with the recorded variants |
| `<line>_histograms.png` | histograms of the two scores over all proteins of the line, with the flag thresholds (red, dashed) and any documented claim (black) and any absence confirmed by the literature check (orange: solid, protein-level evidence; dashed, another published statement) |

`00_index_of_cell_lines.tsv` gives the counts for every line. One folder up, `candidates_well_studied_proteins_RNA_only.tsv` (case 2, expression
checks only) and `candidates_well_studied_proteins_RNA_and_genetic.tsv` (case 1, expression and genetic checks) collect the flagged pairs of all
proteins with at least 1,000 PubMed articles in every cell line, ranked by the implausibility score, with `widely_used_line` marking the 26 widely
used lines from which the 40 pairs of the literature check were taken.

Columns: `implausibility_score` (claim-plausibility model, 0–1; higher = less plausible; `score_flag` = yes at ≥ 0.72); `observed_nTPM` (Human Protein
Atlas RNA level in the line); `expected_nTPM` (level predicted by the denoising autoencoder from the rest of the line's transcriptome; only for the
12,000 most variable genes); `observed_over_expected` (lower = less plausible; `ratio_flag` = yes below 0.46); `documented_claims` (published
erroneous claims of this protein in this line, S. David preprint); `pubmed_articles` (articles linked to the gene in NCBI gene2pubmed, a guide to
how often the protein is studied); `literature_check` and `literature_sources_verbatim` (for the 40 pairs checked against the literature:
the classification and each source with its PubMed/PMC identifier and the verbatim statement; `literature_check_top40.md` gives the full record); `cellosaurus_truncating_variants` (stop-gain, frameshift, canonical splice-site
variants or deletion of the gene recorded in Cellosaurus); `genetic_flag` (yes when biallelic: homozygous, hemizygous, or two different truncating
variants); `flagged_by` (which checks flag the pair). Rows are sorted by the implausibility score.

A flag marks a claim of this protein in this line for which evidence of expression is worth requesting (for example a positive control or a
knockout lane); it is not proof that the protein is absent. Reference RNA data describe untreated cells, so treatment, overexpression or
knockdown reported in a study must be taken into account. Produced by `code/73b_candidates_by_cell_line.py`.
