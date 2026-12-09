<p align="center">
  <img src="./docs/images/wb_integrityatlas_logo.png" alt="WB-IntegrityAtlas" width="900"/>
</p>

<h1 align="center">WB-IntegrityAtlas</h1>

<p align="center">
<b>A biology-informed framework for evaluating western blot protein-identity claims using proteome-scale molecular-weight neighbourhoods.</b>
</p>

<p align="center">
<img src="https://img.shields.io/badge/Python-3.9+-blue.svg">
<img src="https://img.shields.io/badge/Platform-Linux%20%7C%20macOS%20%7C%20Windows-green.svg">
<img src="https://img.shields.io/badge/License-MIT-orange.svg">
<img src="https://img.shields.io/badge/Status-Research-purple.svg">
</p>

---

## Overview

WB-IntegrityAtlas is a biology-informed computational framework developed to support the evaluation of western blot protein-identity claims.

Unlike conventional image-forensics tools, which detect duplicated or manipulated images, WB-IntegrityAtlas evaluates the **biological context** surrounding a reported protein by characterising the complexity of its molecular-weight neighbourhood within the reference proteome.

The framework integrates

- Protein density
- Common loading and compartment markers
- Frequently studied signalling proteins
- Audit-relevant protein families

to identify molecular-weight regions where protein-identity claims may require stronger supporting biological evidence.

---

## Graphical Overview

<p align="center">
<img src="./docs/images/wb_integrityatlas_workflow.png" width="1000">
</p>

**WB-IntegrityAtlas workflow.** Starting from a reference proteome, the pipeline calculates theoretical molecular weights, organises proteins into molecular-weight neighbourhoods, annotates proteins using biologically relevant audit features, computes neighbourhood-level statistics, assigns audit-priority categories, and generates publication-ready outputs for biology-informed western blot review. A downstream module (`wb_mw_auditability.py`, described below) then extends this discrete, fixed-bin atlas with a continuous, Gaussian-kernel molecular-weight auditability analysis.

The framework as extended in revision R1 (gel masses, evidence layers, browser Explorer) is shown in [Revision R1 additions](#revision-r1-additions-scientific-reports) below, with screenshots of the Explorer.

---

## Why WB-IntegrityAtlas?

Western blot integrity assessment has traditionally focused on detecting:

- duplicated panels
- inappropriate image manipulation
- image splicing
- image reuse
- AI-generated scientific images

Although these approaches are extremely valuable, they do not determine whether a western blot band actually represents the reported protein.

Protein identity depends upon biological evidence including

- theoretical molecular weight
- neighbouring proteins with similar migration
- loading controls
- signalling proteins
- protein-family relationships
- antibody specificity
- orthogonal validation

WB-IntegrityAtlas addresses this complementary problem by providing proteome-wide biological context for western blot interpretation.

---

# Key Features

✓ Proteome-wide molecular-weight atlas

✓ Automatic theoretical molecular-weight calculation

✓ Protein-density analysis

✓ Common loading-control annotation

✓ Compartment-marker annotation

✓ Signalling-protein annotation

✓ Audit-relevant protein-family annotation

✓ Molecular-weight neighbourhood construction

✓ Audit-priority scoring

✓ Comprehensive PDF report generation

✓ Continuous, Gaussian-kernel molecular-weight auditability analysis

✓ Query-specific molecular-weight auditability for one or several claimed/observed bands

✓ Legacy 2-kDa bin versus continuous Gaussian comparison

✓ Documented protein-substitution case mapping (illustration; manuscript Figure 3)

✓ Species-independent design

---

# Workflow

```
Reference proteome FASTA
            │
            ▼
Sequence parsing
            │
            ▼
Theoretical molecular-weight calculation
            │
            ▼
Protein assignment into 2-kDa neighbourhoods
            │
            ▼
Biological annotation

    • Protein density
    • Common markers
    • Signalling proteins
    • Protein families

            │
            ▼
Neighbourhood summarisation
            │
            ▼
Audit-burden scoring
            │
            ▼
Audit-priority classification
            │
            ▼
Generated outputs

• Protein atlas
• Bin summary
• Figures
• PDF report
            │
            ▼
Downstream: continuous Gaussian-kernel
molecular-weight auditability analysis
(wb_mw_auditability.py)
```

---

# Repository Structure

```
WB-IntegrityAtlas/

wb_integrity_atlas_full_report.py      Main atlas-generation pipeline
wb_integrity_atlas_externalized.py     Legacy implementation (annotation and scoring functions)
wb_mw_auditability.py                  Continuous molecular-weight auditability analysis (downstream module)
wb_check_claim.py                      Command-line evidence profile for one claimed band (revision R1)
outdated/                              Superseded command-line material (first-release command summary and file list; exploratory source ranking)

configs/                               Species-specific annotation files (markers, signalling prefixes, family patterns)
malpractice/                           Publicly documented protein-substitution cases, per species
UP000005640_9606.fasta                 Human reference proteome
human_wb_atlas/                        Human atlas output
datasets_used/                         Proteomes and atlas outputs of the other five species (and mouse Swiss-Prot only)
demo_human_subset.fasta, demo_full_output/, reference_full_output/
                                       Demo input and reference outputs
docs/                                  Browser Explorer (docs/explorer/) and README images (docs/images/)
.github/workflows/pages.yml            Publishes docs/ with GitHub Pages
revision_R1/                           Every script and result of the revision analyses (see revision_R1/README_REVISION.md)
revision_R1/inputs/                    The downloaded data the analyses read (files or documented subsets; revision_R1/inputs/SOURCES.md)
REVISION_R1_CHANGES.md                 What the revision added or changed, folder by folder

requirements.txt, LICENSE, README.md
```

---

# Installation

Clone the repository

```bash
git clone https://github.com/MrityunjayCEGLAB/WBintegrityAtlas_ScientificReports.git

cd WBintegrityAtlas_ScientificReports
```

Install dependencies

```bash
python -m pip install -r requirements.txt
```

or

```bash
pip install pandas matplotlib reportlab numpy
```

Python 3.10 or newer is recommended for `wb_mw_auditability.py`; the rest of the pipeline supports Python 3.9+. Tested with Python 3.11, pandas 2.2, numpy 1.26, matplotlib 3.9 and reportlab 4.4; the analyses in `revision_R1/` additionally need SciPy (>= 1.11), openpyxl, scikit-learn, Biopython and statsmodels, and optionally PyTorch and fair-esm for the neural-network steps (see `requirements.txt`).

---

# Required Inputs

The main pipeline requires:

### 1. Reference proteome FASTA

Example

```
UP000005640_9606.fasta
```

---

### 2. Marker annotation

```
configs/human_marker_genes.tsv
```

Contains

- gene symbols
- marker categories
- notes

---

### 3. Signalling prefixes

```
configs/human_signaling_prefixes.tsv
```

Contains

- signalling prefixes
- pathway annotations

---

### 4. Protein-family annotations

```
configs/human_family_patterns.tsv
```

Contains

- family names
- regular-expression patterns
- biological categories

---

### 5. Malpractice dataset (optional)

```
malpractice/human_reported_malpractice_cases.tsv
```

Used for mapping documented protein-substitution cases onto the atlas.

---

# Running WB-IntegrityAtlas

Example:

```bash
python wb_integrity_atlas_full_report.py \
--proteome-fasta UP000005640_9606.fasta \
--marker-file configs/human_marker_genes.tsv \
--signaling-prefix-file configs/human_signaling_prefixes.tsv \
--family-pattern-file configs/human_family_patterns.tsv \
--malpractice-file malpractice/human_reported_malpractice_cases.tsv \
--species-name "Homo sapiens" \
--outdir human_wb_atlas
```

---

# Outputs

Each analysis generates the following outputs.

---

## Protein Atlas

```
proteome_wb_integrity_atlas.csv
```

Contains one row per protein including

- accession
- protein name
- gene symbol
- sequence length
- theoretical molecular weight
- molecular-weight neighbourhood
- marker annotation
- signalling annotation
- protein-family annotation
- audit-burden score
- audit-priority category
- defensive review recommendation

---

## Molecular-Weight Bin Summary

```
mw_bin_summary.csv
```

Contains

- protein count
- marker count
- signalling count
- family count
- representative proteins
- dominant families
- audit-burden score
- audit priority

---

## Figures

High-resolution publication-quality figures including

- Molecular-weight distribution

- Protein-density distribution

- Marker distribution

- Signalling-protein distribution

- Audit-burden distribution

---

## PDF Report

```
western_blot_integrity_atlas_full_report_with_plots.pdf
```

Contains

- summary statistics

- methods

- publication-quality figures

- molecular-weight neighbourhood tables

- highest-priority regions

- integrity recommendations

---

# Molecular-Weight Auditability Analysis (`wb_mw_auditability.py`)

## Purpose

`wb_mw_auditability.py` is a downstream analysis module for the Western Blot Integrity Atlas.

Run it **after** `wb_integrity_atlas_full_report.py`. The upstream full-report pipeline creates the annotated per-protein atlas and molecular-weight bin summary. This script then replaces fixed-bin-only density interpretation with continuous molecular-weight compatibility calculations while preserving and extending the marker, signalling, protein-family, and documented-case annotations already generated upstream.

> **The module is intended for defensive research-integrity auditing.** Molecular-weight similarity, annotation density, or a high contextual audit-burden score is **not** evidence of fabrication, substitution, or protein identity. These metrics indicate where molecular weight alone is less discriminative and where additional validation or provenance is especially useful.

## Required upstream files

The atlas directory should normally contain:

```text
proteome_wb_integrity_atlas.csv
mw_bin_summary.csv
reported_malpractice_bins.csv       # optional
western_blot_integrity_atlas_report.pdf
...
```

The required input is:

```text
proteome_wb_integrity_atlas.csv
```

The script automatically reuses annotation columns written by the upstream full-report pipeline, including, when available:

```text
gene_primary
accession
protein_name
mw_kda
is_marker
marker_categories
is_signaling_prefix
signaling_categories
families
mw_bin_label
audit_priority
defensive_note
```

`mw_bin_summary.csv` is optional but recommended because it enables direct legacy 2-kDa versus Gaussian comparison outputs.

No marker, signalling-prefix, or family-pattern TSV needs to be supplied again if `proteome_wb_integrity_atlas.csv` was generated correctly by `wb_integrity_atlas_full_report.py`.

## Installation

Python 3.10 or newer is recommended.

```bash
pip install numpy pandas matplotlib
```

## Basic use

```bash
python wb_mw_auditability.py /path/to/wb_integrity_atlas_out
```

## Query one claimed or observed band

```bash
python wb_mw_auditability.py \
    /path/to/human_wb_atlas \
    --query-mw 42.0
```

## Query several claimed or observed bands

```bash
python wb_mw_auditability.py \
    /path/to/human_wb_atlas \
    --query-mw 42.0,45.7,55.0,100.3
```

## Recommended analysis command

```bash
python wb_mw_auditability.py \
    /path/to/human_wb_atlas \
    --bin-width 2 \
    --tolerance-kda 2 \
    --sigma-kda 1 \
    --kernel-cutoff-sigma 4 \
    --grid-step 0.25 \
    --context-weights 1,1,1,1 \
    --family-min-members 2 \
    --top-family-plots 12 \
    --case-mapping auto
```

## Core molecular-weight model

For an observed or evaluated molecular weight $q$, and theoretical molecular weight $M_j$ of proteome entry $j$, Gaussian compatibility is

$$
K_j(q) = \exp\left[-\frac{(M_j - q)^2}{2\sigma^2}\right].
$$

The Gaussian candidate mass is

$$
A(q) = \sum_j K_j(q).
$$

The normalised molecular-weight compatibility distribution is

$$
p_j(q) = \frac{K_j(q)}{\sum_k K_k(q)}.
$$

Identity entropy is

$$
H(q) = -\sum_j p_j(q)\ln p_j(q).
$$

The effective candidate number is

$$
N_{\mathrm{eff}}(q) = \exp\left[H(q)\right].
$$

MW discriminability is

$$
D_{\mathrm{MW}}(q) = \frac{1}{N_{\mathrm{eff}}(q)}.
$$

A hard-window count is retained as a complementary, easy-to-interpret quantity:

$$
N_{\delta}(q) = \sum_j \mathbf{1}\left(|M_j - q| \leq \delta\right).
$$

## Gaussian annotation context

The script does **not** insert markers, signalling annotations, or protein families into the entropy calculation. Entropy remains an identity-ambiguity measure based solely on molecular-weight compatibility.

Instead, annotations are projected onto the same continuous molecular-weight axis using the same Gaussian kernel.

For marker indicator $I_j^{(M)}$:

$$
G_M(q) = \sum_j K_j(q)\, I_j^{(M)}.
$$

For signalling indicator $I_j^{(S)}$:

$$
G_S(q) = \sum_j K_j(q)\, I_j^{(S)}.
$$

For configured family-membership count $F_j$:

$$
G_F(q) = \sum_j K_j(q)\, F_j.
$$

This avoids artificial discontinuities at arbitrary 2-kDa bin edges and preserves the interpretation of each annotation layer.

## Contextual audit-burden index

The script converts molecular-weight ambiguity and each annotation-context signal to an empirical percentile. Let

```text
Q_A(q) = ambiguity percentile
Q_M(q) = marker-context percentile
Q_S(q) = signalling-context percentile
Q_F(q) = family-context percentile
```

The contextual audit-burden index is

$$
B_{\mathrm{ctx}}(q) = w_A Q_A(q) + w_M Q_M(q) + w_S Q_S(q) + w_F Q_F(q),
$$

where

$$
w_A + w_M + w_S + w_F = 1.
$$

The default CLI setting is:

```text
--context-weights 1,1,1,1
```

which is normalised internally to:

```text
0.25, 0.25, 0.25, 0.25
```

The corresponding contextual auditability index is

$$
A_{\mathrm{ctx}}(q) = 1 - B_{\mathrm{ctx}}(q).
$$

The 0 to 100 scores are simple rescalings of these indices.

The weights are configurable. For example:

```bash
--context-weights 2,1,1,1
```

places twice as much relative weight on MW ambiguity as on each annotation layer.

## Why annotations are handled separately from entropy

Marker, signalling, and family labels are biological or audit-context annotations. They do not constitute independent evidence that a candidate protein generated a band.

Putting them directly into $p_j(q)$ would silently convert annotation status into a prior probability of protein identity. That would require a biological model and empirical calibration that the atlas does not currently provide.

The implemented approach therefore keeps two layers separate:

```text
MW identity ambiguity
    Gaussian compatibility
    normalised candidate distribution
    entropy
    effective candidate number

Audit context
    marker Gaussian mass
    signalling Gaussian mass
    family Gaussian mass
    percentile normalisation

Combined reporting layer
    contextual audit-burden index
```

## Main outputs

All previous molecular-weight auditability outputs are retained.

```text
mw_auditability_analysis/
├── analysis_parameters.txt
├── TSV/
│   ├── protein_mw_auditability.tsv
│   ├── mw_bin_auditability.tsv
│   ├── mw_grid_information.tsv
│   ├── mw_auditability_summary.tsv
│   ├── top_ambiguous_proteins.tsv
│   ├── top_distinctive_proteins.tsv
│   ├── family_gaussian_profiles.tsv
│   └── legacy_2kda_vs_gaussian_context.tsv
├── Figures/
│   ├── Figure_MW_distribution.*
│   ├── Figure_MW_density_and_effective_candidates.*
│   ├── Figure_protein_auditability_scatter.*
│   ├── Figure_ambiguity_distribution.*
│   ├── Figure_bin_rankings.*
│   ├── Figure_auditability_landscape.*
│   ├── Figure_nearest_neighbor_gap.*
│   ├── Figure_summary_multipanel.*
│   ├── Figure_annotation_context_gaussian.*
│   ├── Figure_contextual_audit_burden.*
│   ├── Figure_ambiguity_vs_contextual_burden.*
│   ├── Figure_family_context_heatmap.*
│   ├── Figure_legacy_2kda_vs_gaussian.*
│   └── Figure_contextual_summary_multipanel.*
├── Query_MW/
└── Case_Mapping/
```

Each figure is written as PNG, PDF, and SVG.

## Query-specific outputs

For:

```bash
--query-mw 42.0,45.7
```

the module creates:

```text
Query_MW/
├── query_mw_summary_all.tsv
├── query_mw_annotation_context_all.tsv
├── 42.0_kDa/
│   ├── query_mw_summary.tsv
│   ├── query_mw_summary_wide.tsv
│   ├── query_mw_candidates.tsv
│   ├── query_mw_local_landscape.tsv
│   ├── query_mw_annotation_context.tsv
│   ├── query_mw_family_context.tsv
│   └── Figures/
└── 45.7_kDa/
    └── ...
```

The candidate table includes all proteome entries and preserves upstream marker, signalling, and family annotations. It adds:

```text
mw_difference_kda
absolute_mw_difference_kda
within_hard_window
gaussian_weight
normalized_compatibility
compatibility_rank
```

## Family context output

`family_gaussian_profiles.tsv` contains a continuous Gaussian profile for each configured family with at least `--family-min-members` matching proteins.

Default:

```bash
--family-min-members 2
```

The number of family traces shown in the heatmap is controlled by:

```bash
--top-family-plots 12
```

## Legacy 2-kDa versus Gaussian comparison

If `mw_bin_summary.csv` exists, the script reads it and evaluates the continuous Gaussian model at the centre of every legacy bin.

It writes:

```text
legacy_2kda_vs_gaussian_context.tsv
```

and:

```text
Figure_legacy_2kda_vs_gaussian.*
```

This directly documents what changes when hard bin boundaries are replaced by smooth MW neighbourhoods.

The legacy panel retains the original 2-kDa-bin concept. The Gaussian panel maps the same representative proteins onto the continuous effective-candidate landscape.

> Case mapping is an audit illustration based on documented examples. It must not be interpreted as implying that proteins of similar molecular weight are interchangeable.

## Important CLI options

| Option | Default | Meaning |
|---|---:|---|
| `--bin-width` | 2.0 | Descriptive MW bin width |
| `--tolerance-kda` | 2.0 | Hard-window half-width |
| `--sigma-kda` | 1.0 | Gaussian MW compatibility scale |
| `--kernel-cutoff-sigma` | 4.0 | Computational Gaussian cutoff |
| `--grid-step` | 0.25 | Continuous MW grid spacing |
| `--context-weights` | `1,1,1,1` | Ambiguity, marker, signalling, family weights |
| `--family-min-members` | 2 | Minimum family membership for profiles |
| `--top-family-plots` | 12 | Families shown in heatmap |
| `--query-mw` | none | One or comma-separated query MW values |
| `--case-mapping` | auto | Case-mapping behaviour |
| `--dpi` | 400 | PNG resolution |

## Recommended sensitivity analysis

For a manuscript, rerun at several Gaussian scales:

```text
sigma = 0.5, 1, 2, 3, and 5 kDa
```

and compare the rank ordering of MW neighbourhoods.

The default $\sigma = 1\ \text{kDa}$ should be treated as an analysis parameter, not as a universal physical resolution of every western-blot experiment.

## Interpretation rules

High `mw_effective_candidate_number` means high MW-based identity ambiguity.

High `mw_discriminability` means greater MW-based identity specificity.

High `marker_gaussian_mass`, `signaling_gaussian_mass`, or `family_membership_gaussian_mass` means the MW neighbourhood is enriched for the corresponding configured annotation context.

High `contextual_audit_burden_index` means the region combines MW ambiguity with audit-relevant annotation context.

**None of these values is a misconduct probability.**

## Reproducibility

The analysis writes active parameters to:

```text
analysis_parameters.txt
```

For manuscript work, archive that file together with the exact upstream FASTA, annotation TSVs, `proteome_wb_integrity_atlas.csv`, `mw_bin_summary.csv`, and optional malpractice TSV.

---

# Species Support

The framework is fully configurable.

Changing

- reference proteome

- marker annotations

- signalling annotations

- family annotations

allows straightforward adaptation to additional organisms without modifying the underlying workflow. This has been directly validated across six reference proteomes (human, chicken, cow, Drosophila melanogaster, mouse, and yeast) spanning vertebrate, invertebrate, and fungal lineages, for both the discrete 2-kDa neighbourhood analysis and the continuous Gaussian-kernel auditability analysis described above.

---

# Intended Applications

WB-IntegrityAtlas may assist

- journal editors

- peer reviewers

- research-integrity investigators

- laboratory researchers

- educators

during

- western blot review

- manuscript assessment

- editorial screening

- biological interpretation of protein identity

- research-integrity training

---

# Important Interpretation

WB-IntegrityAtlas is **not** an image-forensics tool.

The framework **does not**

- detect image manipulation

- identify scientific misconduct

- determine protein identity

- replace expert scientific judgement

Instead, it identifies molecular-weight neighbourhoods where additional supporting evidence may reasonably be requested.

A high audit-priority score, high `mw_effective_candidate_number`, or high `contextual_audit_burden_index` **does not imply**

- wrongdoing

- incorrect protein identity

- fabricated data

It indicates that the surrounding molecular-weight neighbourhood contains numerous biologically plausible alternative proteins and therefore warrants more careful evaluation.

---

# Citation

If you use WB-IntegrityAtlas in your research, please cite

Dwivedi M., Vijay N.

**Beyond Image Duplication: A Proteome-Scale Framework for Auditing Western Blot Protein-Identity Claims**

(Manuscript under review at Scientific Reports.)

---

# Licence

MIT License (code). Third-party data sets in `datasets_used/`, `revision_R1/inputs/` and `revision_R1/public_data/` remain under the terms of their providers, which are documented with each source (`revision_R1/inputs/SOURCES.md`, the `SOURCES.md` file in each folder and the provenance sheet of Additional file 6).

---

# Acknowledgements

The authors thank members of the Computational Evolutionary Genomics Laboratory, IISER Bhopal, for discussions and feedback during the development of WB-IntegrityAtlas.

---

## Disclaimer

WB-IntegrityAtlas is intended exclusively as a defensive research-integrity and educational resource.

It should be used to support transparent, evidence-informed evaluation of western blot protein-identity claims alongside experimental validation and expert scientific judgement. The framework is not intended to diagnose scientific misconduct or replace established editorial or institutional investigation procedures.


---

# Revision R1 additions (Scientific Reports)

Every file added or changed in the revision is listed in [`REVISION_R1_CHANGES.md`](REVISION_R1_CHANGES.md); the revision analyses and their run order are in [`revision_R1/README_REVISION.md`](revision_R1/README_REVISION.md).

## The revised framework in pictures

<p align="center"><img src="./docs/images/revision_framework_figure1.png" width="1000" alt="Revised WB-IntegrityAtlas workflow"></p>

**Workflow (Figure 1).** Proteins of six reference proteomes are placed in 2-kDa neighbourhoods by theoretical mass and, for human, by gel (apparent) mass: measured by gel-slice mass spectrometry (PUMBA) for 7,648 proteins and predicted from sequence features and the ESM-2 protein language model for the rest. Neighbourhoods are scored for crowding, markers, signalling proteins and families. Four claim-level evidence layers follow: the gel mass, antibody evidence (tiers T0–T4 and antigen and epitope sequences shared with co-migrating proteins), protein existence with detected isoforms, modifications and cleavage fragments, and expression in the claimed sample. Together with the band-position test, they class a claim as contradicted, unverified or consistent.

<p align="center"><img src="./docs/images/revision_editor_workflow_figure4.png" width="1000" alt="Reviewer workflow for a claimed band"></p>

**Reviewer workflow (Figure 8).** A claimed band (protein, cell line or tissue, band mass) is mapped to the gel-mass atlas; then the sample, the antibody and the known forms of the protein are checked. Consistent claims go to routine review; contradicted or high-priority claims lead to a request for specific evidence (uncropped blot with ladder, antibody identifiers, specificity control).

### The Explorer

<p align="center"><img src="./docs/images/explorer_protein_view.png" width="900" alt="Explorer protein view for GAPDH"></p>

**Look up a protein.** For GAPDH the Explorer shows the measured gel mass (37.0 kDa) next to the theoretical mass, the neighbourhood and its priority, the effective candidate number, antibody evidence (catalogued, Antibody Registry, western-blot-validated, evidence tier), shared antigen and epitope sequences, and an evidence profile that continues with known cleavage fragments, isoforms and what to ask the authors for.

<p align="center"><img src="./docs/images/explorer_band_check.png" width="900" alt="Explorer band check at 37 kDa"></p>

**Check a band.** For a band at 37 kDa the Explorer reports the neighbourhood, its counts and score, fixed-window and proportional candidate numbers, a plain-language interpretation, the effective-candidate-number landscape with the query marked, and the closest proteins by gel mass.

<p align="center"><img src="./docs/images/explorer_sample_check.png" width="900" alt="Explorer sample check for E-cadherin in HeLa"></p>

**Sample check.** For E-cadherin (CDH1) claimed in HeLa cells the RNA level is 0.5 nTPM, while the rest of the HeLa transcriptome predicts about 7.4 nTPM; the neural expected-expression check therefore flags the claim, and the optional protein-level check (ProCan) agrees. The tab then lists the proteins expressed in HeLa that could give a band at that mass.

### What the analyses showed

<p align="center"><img src="./docs/images/revision_robustness_controls_figure5.png" width="850" alt="Robustness and negative controls"></p>

**Robustness and negative controls (Figure 4).** Neighbourhood scores are stable under random perturbation of the four weights and the density cap (A), the effective candidate number behaves consistently across smoothing widths (B), random, mass-restricted and mass-matched protein sets set the baseline for the documented-case mapping (C), and the full score is compared with a density-only score for every neighbourhood (D).

<p align="center"><img src="./docs/images/revision_independent_tests_figure6.png" width="850" alt="Tests with independent data"></p>

**Tests with independent data (Figure 5).** Gel masses reshape the crowding landscape (A); documented relabelling sources are well-studied proteins rather than near mass neighbours (B); in 230 published claims of proteins in cell lines that cannot express them, expression checks separate problematic from comparison claims far better than the mass flag (C); modifications shift migration (D); antibody-evidence tiers differ between protein groups (E); and same-size bands from other proteins are commonest for polyclonal and rarest for recombinant antibodies (F).

<p align="center"><img src="./docs/images/comigration_map_figure6.png" width="850" alt="Co-migration map of potential antibody cross-reactivity"></p>

**Co-migration map of potential antibody cross-reactivity (Figure 6).** Each pair of human proteins that share an eight-residue stretch of a Human Protein Atlas antigen (A) or a mapped linear B-cell epitope (B) is placed at the masses of both proteins. The links concentrate on the diagonal: 31% of antigen links and 68% of epitope links join proteins within 10% of each other's mass, compared with 8% and 6% for random proteins (C, D), so a cross-reactive band tends to appear at the expected size. Of nine cross-reactions documented on western blots, the five between paralogues lie within 12% of the target's gel mass, and each of these off-targets ranks among the ten proteins sharing most sequence with it (E, F) (`revision_R1/45_immunogen_cross_reactivity.py`, `45b_iedb_epitope_sharing.py`).

<p align="center"><img src="./docs/images/sample_check_new_losses_figure7.png" width="1000" alt="Losses of expression found outside the documented claims"></p>

**Losses of expression found by the sample check outside the documented claims (Figure 7).** In LNCaP cells, the implausibility score (A) and the observed/expected RNA ratio (B) place PTEN (documented claim, black) and seven proteins whose loss published sources confirm (orange) among the flagged proteins; observed and expected RNA of all 16 confirmed pairs (C); outcome of the literature check of the 40 highest-scoring flagged pairs (D). Every quoted statement is checked against its saved source (`revision_R1/73_sample_check_all_pairs.py`, `73b_candidates_by_cell_line.py`, `73c_verify_literature_quotes.py`; sources in `revision_R1/inputs/literature_sample_check/`).

<p align="center"><img src="./docs/images/evidence_layers_worked_example_figure8.png" width="1000" alt="Contribution of the evidence layers and a worked example"></p>

**Contribution of the evidence layers and a worked example (Additional file 3, Figure S7.11).** Overall evidence status of documented relabelling pairs and of claims in cell lines that cannot express the protein (A); share of each set flagged by each evidence layer, with cluster bootstrap intervals (B); and two relabellings established by the US Office of Research Integrity, run through `wb_check_claim.py`: bands presented as MEKK1 (MAP3K1) and reused from a MEK6 (MAP2K6) image (C), and bands presented as myogenin and reused from a GAPDH image (D). In both, the reused band lies outside the positions consistent with the claimed protein, so both claims are classed as contradicted (`revision_R1/68_layer_stacking_worked_example.py`).

**Overall evidence status.** The Explorer combines the layers in a decision table: a claim is *contradicted* when the band lies outside the expected position of the claimed protein or the sample check flags it, *unverified* when the protein has no antibody supported for western blotting or no protein-level evidence, and *consistent* otherwise. Each benchmark is evaluated in its own way and reported separately: this status classed 66% of documented relabelling pairs and 74% of claims in cell lines that cannot express the protein as contradicted; applied to the same proteins in the other cell lines (comparison claims), the decision table queries 14% (`revision_R1/64_band_position_and_overall_status.py`, `36c_bootstrap_fixed_rules.py`).


## Interactive Explorer (no programming needed)

A complete user guide, covering every input, where to enter it, each tab, the evidence profile line by line and recommended workflows, is in [`docs/explorer/EXPLORER_USER_GUIDE.md`](docs/explorer/EXPLORER_USER_GUIDE.md).

`docs/explorer/` contains a static, browser-only web interface: search by gene symbol, UniProt accession or protein name, query a claimed/observed molecular weight (with adjustable sigma and window), browse all 2-kDa neighbourhoods, for six species (plus a Swiss-Prot-only mouse dataset). Run locally with `cd docs/explorer && python3 -m http.server 8000` and open http://localhost:8000. It can be hosted with GitHub Pages (Settings > Pages > deploy from branch `master` (the default branch), folder `/docs`; the page would then be at `https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/explorer/` - this URL works only after the maintainers enable Pages). `node docs/explorer/test_explorer.js` verifies the in-browser mathematics against Python reference values.

## The audit-burden score (as implemented)

For neighbourhood *i*: `B_i = 0.05 * min(N_i, 400) + 5.0 * M_i + 1.5 * S_i + 0.75 * F_i`, where N = proteins, M = common loading/compartment marker proteins, S = signalling-prefix proteins and **F = number of distinct audit-relevant protein families represented in the bin** (not the number of family-tagged proteins; the latter is available as a count of non-empty `families` entries in the protein table). Priority: high >= 90th percentile, elevated >= 75th percentile of the bin scores of that proteome (so about 10% of bins are "high" by construction). Scores are not comparable between species. A high priority is **not** evidence of misidentification or misconduct.

## Reproducing the revision analyses

`revision_R1/` contains every script and result table generated for the revision (sensitivity analyses, annotation contribution, negative controls, Swiss-Prot/isoform/processing analyses, tissue/compartment pools, figures) and `revision_R1/README_REVISION.md` gives the run order. The input proteomes (entry counts, Swiss-Prot/TrEMBL composition, MD5 checksums, UniProt release) are listed under [Data sources and checksums](#data-sources-and-checksums) below. Species configuration files for all six proteomes are in `configs/` and `malpractice/`.

Example commands for each species (run from the repository root):

```bash
python wb_integrity_atlas_full_report.py --proteome-fasta datasets_used/mouse_UP000000589_10090.fasta \
  --marker-file configs/mouse_marker_genes.tsv --signaling-prefix-file configs/mouse_signaling_prefixes.tsv \
  --family-pattern-file configs/mouse_family_patterns.tsv --malpractice-file malpractice/mouse_reported_malpractice_cases.tsv \
  --species-name "Mus musculus" --outdir mouse_wb_atlas
python wb_mw_auditability.py mouse_wb_atlas --sigma-kda 1 --query-mw 36.0,42.0
# fruit fly / yeast use configs/drosophila_*.tsv and configs/yeast_*.tsv
```


## Running the Explorer from a server (host / port options)
```bash
cd docs/explorer
python3 serve.py                      # listens on 0.0.0.0:8000 (all interfaces)
python3 serve.py --host 0.0.0.0 --port 8080
python3 serve.py --host 127.0.0.1     # this machine only
```
Open `http://<server-ip>:<port>/`. If the port is firewalled use an SSH tunnel: `ssh -L 8000:localhost:8000 user@server`, then open http://localhost:8000/. The same folder is what GitHub Pages serves.

## Hosting free on GitHub Pages
`docs/index.html` redirects to `docs/explorer/`, and `.github/workflows/pages.yml` deploys `docs/` automatically. After pushing to the default branch (`master`): repository **Settings > Pages > Build and deployment > Source: GitHub Actions** (or "Deploy from a branch", branch `master`, folder `/docs`). The site appears at `https://<user>.github.io/<repo>/` (expected: `https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/`).

## Source-ranking tool (exploratory)
`python outdated/wb_rank_sources.py GAPDH --top 20` lists proteins most likely to be the true source of a band relabelled as the claimed protein, using a model fitted on publicly documented relabelling pairs (`revision_R1/inputs/public_cases/`). Leave-one-document-out validation (38 curated pairs, 16 documents): true source in the top 1% of ~20,000 proteins for 53% of pairs and in the top 5% for 79% (random 1% / 5%). The strongest feature is research attention (PubMed articles per gene). Prioritisation aid only.

## Sample check: is the claim plausible in the cell line used?
The Explorer tab **Sample check (cell line)** and the equivalent command `python3 wb_check_claim.py CASP3 MCF-7` report the following for "a band labelled <protein> in <cell line>":
1. Is the claimed protein expressed in that line? RNA level (Human Protein Atlas, 1,206 cell lines), its percentile among lines, and an implausibility score from a logistic model trained on 230 documented erroneous reports of protein expression in cell lines with genetic deletions or mutations (David 2026, preprint; leave-one-protein-out AUC 0.84; the flag fires for 10% of comparison claims). The score runs from 0 to 1 and a **higher** score means a less plausible claim (flag at 0.72 or above).
2. Which proteins expressed in that line could give a band at that mass (Gaussian compatibility x expression)?
3. **Neural expected-expression check (label-free).** A denoising autoencoder (a neural network) learnt, from all 1,206 cell lines and the 12,000 most variable genes, without any of the documented claims, what each line should express given the rest of its transcriptome (cross-validated by cell line). The check reports the expected RNA level of the claimed protein in that line and flags the claim when the observed level is far below it (observed < 0.46 x expected; this threshold flags 10% of comparison claims). A **lower** observed/expected ratio means a less plausible claim. It flagged 18 of the 25 documented protein-cell line combinations (171 of the 230 claims), more than the RNA level alone (14) or the trained score (11), and flags about 7% of all modelled gene-line pairs (`revision_R1/36_neural_expected_expression.py`, `36b_...`). The verdict is CHECK when either the trained score or the neural check flags, and says which one did.
4. **Genetic check (Cellosaurus).** Expression cannot reveal a protein lost through a mutation that leaves the transcript in place: Jurkat cells, for example, carry two BAX frameshift alleles but express BAX RNA at 68.8 nTPM, 0.68 times the level predicted from the rest of their transcriptome, so neither expression check flags "BAX in Jurkat". The tools therefore also show truncating variants (stop-gain, frameshift, canonical splice site, gene deletion) recorded in Cellosaurus for the claimed gene and line (`docs/explorer/data/celllines/lof.json`), and flag the claim when the variant is biallelic. Five of the seven documented combinations missed by the expression checks carry such a record, but the documented claims were selected with reference to the same records, so this check is not used in any evaluation (`revision_R1/73_sample_check_all_pairs.py`).

Both expression scores for every protein-cell line pair (23.3 million pairs), their distributions and threshold counts are in `revision_R1/results/73_sample_check_pairs/` (`all_pairs_part1-4.tsv.gz`, `threshold_counts.tsv`, `Figure_S7_9_sample_check_by_cell_line.png` for the 20 cell lines of the documented claims and `Figure_S7_10_sample_check_new_cases.png` for the 7 further lines with a loss confirmed by the literature check).

**Candidate proteins for every cell line.** `revision_R1/results/73_sample_check_pairs/candidates_by_cell_line/` has one folder per cell line (1,206 folders; index in `00_index_of_cell_lines.tsv`). Each folder holds `<line>_RNA_only.tsv` (proteins flagged by the expression checks alone, with the implausibility score, observed and expected RNA and their ratio), `<line>_RNA_and_genetic.tsv` (the same proteins plus those with a biallelic truncating variant recorded in Cellosaurus, with the variants) and `<line>_histograms.png` (both scores over all proteins of the line, with the thresholds, the documented claims in black and the losses confirmed by the literature check in orange). The expression checks flag a median of about 1,950 proteins per line, mostly proteins seldom studied in that line; Cellosaurus records biallelic truncating variants (stop-gain, frameshift, canonical splice site or gene deletion; promoter variants such as TERT C228T are not counted) for 424 pairs in 329 lines, and the genetic check adds 144 pairs to the 2.47 million flagged by expression. Of the 40 highest-scoring flagged pairs of well-studied proteins in widely used lines, none of them among the documented claims, published sources report loss of expression for 16 (12 at the protein level), and 15 of these have no truncating variant recorded in Cellosaurus (for example GSTP1 and CD44 in LNCaP, silenced by promoter methylation; `literature_check_top40.md`). The verbatim statements of these sources are in the `literature_check` and `literature_sources_verbatim` columns of the tables. For all proteins with at least 1,000 PubMed articles, `candidates_well_studied_proteins_RNA_only.tsv` (expression checks only; 83,850 pairs in all lines, 1,817 in 26 widely used lines) and `candidates_well_studied_proteins_RNA_and_genetic.tsv` (with the genetic check; 111 more pairs, such as RB1 in DU145 and PTEN in U-87 MG) list every flagged pair, ranked by the implausibility score. Produced by `revision_R1/73b_candidates_by_cell_line.py`.
A high-priority neighbourhood applies to 67% of proteins on theoretical masses and 51% on gel masses, whereas the expression checks are set to flag about 10% of claims for the same proteins in other cell lines; each benchmark (documented relabellings, published claims in cell lines that cannot express the protein) is evaluated in its own way and reported separately. `python3 wb_check_claim.py --list-lines` lists the cell-line names.

## Observed SDS-PAGE masses
The Explorer's protein view shows each protein's observed SDS-PAGE mass where measured (PUMBA, Mylonas et al. 2023, J Mol Biol 435:167933; PRIDE PXD026750, CC0; 7,648 human proteins with reproducible migration; MS-calibrated scale, compressed above ~100 kDa) and warns when a queried band differs from the theoretical mass by more than 10%. Querying the observed instead of the theoretical mass leaves 88% of neighbourhood classes unchanged (`revision_R1/22_observed_mw_atlas.py`).

## Evidence profile, proportional tolerance, predicted masses and ladder tool
- **Evidence profile** (protein view, Sample check and `wb_check_claim.py`): the claim is described along separate lines instead of one score - mass crowding (2-kDa neighbourhood, ECN, and a proportional +/-10% window / sigma = 3% ECN), where the protein runs on SDS-PAGE (PUMBA measured, or predicted and labelled as a prediction), independent antibody evidence (Human Protein Atlas western-blot verification; official YCharOS knockout calls from the Only Good Antibodies data feed; vendor datasheet images are not used), sample context, and what to ask the authors for (uncropped blot with ladder, band mass, antibody identifiers/RRID, specificity control, replicates). Both the Explorer ('Layers at a glance') and `wb_check_claim.py` (last line of the profile) also give the **overall evidence status**, a decision table rather than a score: *contradicted* when the band position or the sample check contradicts the claim, otherwise *unverified* when the protein has no antibody supported for western blotting (tiers T0-T2) or no protein-level evidence (UniProt PE2-PE4), otherwise *consistent*. Each layer stays visible, so it is clear which one determines the status.
- **Proportional tolerance**: gels resolve masses roughly on a log scale; in YCharOS knockout data the sigma = 3-5% ECN was more consistent with same-size wrong bands (rho 0.25-0.28, uncorrected P 0.02-0.05, 64 targets) whereas the fixed 1-kDa ECN was not (rho -0.06) (`revision_R1/24_migration_classes_relative_tolerance.py`).
- **Antibody availability**: the evidence profile also gives the number of catalogued commercial antibodies for the claimed protein (Antibodypedia counts via UniProt cross-references), its rank among the proteins within +/-10% of the band, how many of those neighbours have antibodies, the common markers with antibodies among them and the most antibody-rich neighbours. Proteins whose antibodies are at hand are the realistic sources of a relabelled band: in documented cases the source had a median of 2,248 antibodies, against about 161 for random proteins of the same mass. Counts cover all applications, not only western blot.
- **PUMBA per cell line and additional bands**: measured masses in HCT116, HEK293, HeLa, K562 and U2OS (the claimed line is highlighted) and secondary bands that recur in at least two of the 15 PUMBA runs (188 proteins); a band at such a mass is reported as consistent with a documented form of the protein.
- **Protein existence, problematic cell lines and shared epitope sequences**: the evidence profile marks 'missing proteins' (UniProt PE2-PE4, no protein-level evidence), the Sample check warns when the claimed cell line is registered in Cellosaurus as misidentified or contaminated (a cell-line issue, not evidence about the blot), and proteins that share an identical eight-residue stretch with a Human Protein Atlas antigen or an IEDB-mapped epitope of the claimed protein are listed with their masses.
- **Predicted apparent mass** for proteins PUMBA did not measure: the migration shift log2(gel mass / theoretical mass) is predicted by two models trained on the 7,648 PUMBA proteins: gradient boosting on 17 sequence and UniProt features, and a neural network that reads the ESM-2 protein-language-model summary of each sequence together with the same features. The deployed prediction is their average. In five-fold cross-validation with related genes kept in the same fold, 84% of proteins were predicted within 10% of the measured gel mass (gradient boosting alone 80%, theoretical mass 63%). Predictions are shown with an 80% range and labelled as predictions (`revision_R1/35_neural_migration_model.py`; manuscript Additional file 7, Supplementary Methods S8).
- **Ladder tool** ('Check a band' tab): a band's apparent mass is interpolated on a semi-log scale between the two marker bands that bracket it (point-to-point calibration), with a straight-line fit through all markers shown as a check and a warning on extrapolation. Positions can be typed or read by clicking on an image of the blot (the image stays in the browser). Validated on 14 openly licensed blots (data in `revision_R1/public_data/ladder_test/`): held-out markers were predicted with a median error of 2.9% (10.7% for a single straight line), and Human Protein Atlas band sizes were reproduced with a median difference of 2.8%.
- **Which layer calls for evidence**: every evidence profile opens with *Layers at a glance* (mass neighbourhood with the largest term of its score, band position, antibody-evidence tier, protein existence and, in the Sample check, which expression check flagged the claim), and neighbourhood views show the points contributed by each score term. Antibody evidence is independent of mass crowding (tiers T3–T4 cover 20%, 32% and 26% of proteins in routine, elevated and high-priority neighbourhoods; Cramér's V 0.08; `revision_R1/61_evidence_layers_by_priority.py`).
- Example: `python3 wb_check_claim.py SLC7A11 HeLa --mw 37` (SLC7A11 runs at ~37 kDa instead of 55.4 kDa; the profile shows that this agrees with measured migration).

## Apparent (gel) masses are the default for human
A band is read on the gel, so the default human dataset of the Explorer ("Human - gel (apparent) mass [default]") and of `wb_check_claim.py` uses **apparent masses**: the PUMBA measured mass for 7,648 proteins and the predicted apparent mass for the other 13,004 (`revision_R1/28_apparent_mass_atlas.py`). Neighbourhood scores, classes and effective candidate numbers are recomputed on this scale; 51.0% of human proteins sit in high-priority neighbourhoods instead of 67.3% on the theoretical scale (49.4% on a marker-ladder-calibrated scale). The theoretical-mass atlas of the manuscript tables remains available (Explorer dataset "Human - theoretical mass"; `wb_check_claim.py --mass theoretical`), and the other species use theoretical masses for their neighbourhoods; mouse proteins additionally show a gel mass, measured in NIH3T3 cells or transferred from the curated human orthologue, whereas no proteome-scale migration data exist for cow, chicken, fruit fly or yeast. For a predicted mass the band check accepts the model's 80% prediction range.
- `python3 wb_check_claim.py CASP3 MCF-7 --procan` adds an optional protein-level check (ProCan-DepMapSanger, Gonçalves et al. 2022; 949 cell lines, 669 of which match Human Protein Atlas lines). It catches more documented erroneous claims than RNA but also flags many more plausible ones (`revision_R1/30_procan_protein_sample_check.py`), so RNA remains the default.

## Alternative configuration files
- `configs/human_family_patterns_wordboundary.tsv`: family patterns with word boundaries (the released patterns match fragments such as 'actin' in 'interacting'); neighbourhood scores change little (rho 0.97; 4 of 273 neighbourhoods change class).
- `configs/human_marker_genes_extended.tsv`, `configs/human_signaling_prefixes_extended.tsv`: add ACTG1 and KRAS/HRAS/NRAS/EGFR/ERBB/CTNNB/MYC/RAC (listed in the Methods); rho 0.99, 5 neighbourhoods change class.
The released files remain the defaults so that the published numbers are reproduced exactly; pass the alternatives with `--family-pattern-file`, `--marker-file` and `--signaling-prefix-file`.

## Verification of the configuration and documented-case files
Every configured marker symbol, signalling prefix and family pattern was checked against the six proteomes. Recomputing the annotations from `configs/` reproduces the released atlases exactly. A few entries miss their intended protein or over-match: some marker symbols were renamed or have no one-to-one counterpart (mouse `Tubb` is now `Tubb5`; 26 of 36 chicken symbols match), and in the fruit fly lists `Akt1` misses `Akt` while `Med` and `Delta` also tag Mediator subunits and unrelated delta proteins. Corrected annotations change the results very little (highest-scoring neighbourhood unchanged in all five species; Spearman rho at least 0.997), so the released files stay the defaults and reproduce the published numbers. The documented-case files in `malpractice/` were checked row by row against their sources; titles, sample descriptions, source links and approximate masses were corrected and `reported_malpractice_bins.csv` in each output folder was regenerated from the corrected files. The PDF reports in the output folders were not regenerated and show the case table as originally run.

## Data sources and checksums
All proteomes are UniProt **reference proteomes** (one canonical protein sequence per gene; isoforms and additional sequences excluded), downloaded as FASTA from the UniProt FTP site (`https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/reference_proteomes/Eukaryota/<UPID>/<UPID>_<taxid>.fasta.gz`) and used without further filtering. The human file was downloaded on 16 July 2026 and the chicken, cow, mouse, fruit fly and yeast files on 12 August 2026, all from UniProt release 2026_02 (10 June 2026; confirmed from the sequence versions of entries that changed between releases).

| Species | File | Entries | Swiss-Prot (sp) | TrEMBL (tr) | MD5 |
|---|---|---|---|---|---|
| human | `UP000005640_9606.fasta` | 20,652 | 20,329 | 323 | `c4caed2e3027271c56f556c7a5520799` |
| chicken | `datasets_used/chicken_UP000000539_9031.fasta` | 18,372 | 2,316 | 16,056 | `dabd78e850afc34b894ceb477a90554e` |
| cow | `datasets_used/cow_UP000009136_9913.fasta` | 22,714 | 6,048 | 16,666 | `b5d41d3ac2f2b7cbeeed064ce6e9bc8b` |
| fruit fly | `datasets_used/UP000000803_7227.fasta` | 13,817 | 3,838 | 9,979 | `a91f8e8a24f3c768f175b721a9fdcb3e` |
| mouse | `datasets_used/mouse_UP000000589_10090.fasta` | 21,853 | 17,202 | 4,651 | `d877a07eab78f08383915066689f45fa` |
| yeast | `datasets_used/UP000002311_559292.fasta` | 6,066 | 6,066 | 0 | `0d0360c470e186ab358a1031720939c1` |

The revision analyses additionally used (retrieved 25 November 2026, UniProt release 2026_04) the UniProtKB REST TSV of proteome UP000005640 (annotation score, sequence features, subcellular location, antibody cross-references), the UniProt `*_additional.fasta.gz` files for human and mouse, and Human Protein Atlas tissue and cell-line RNA tables; their sources, and those of the other public data sets, are documented in `revision_R1/inputs/SOURCES.md` (the files themselves are in `revision_R1/inputs/`, so that the analyses can be rerun from the repository alone).

