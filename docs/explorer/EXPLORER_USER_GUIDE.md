# WB-IntegrityAtlas Explorer: user guide

The WB-IntegrityAtlas Explorer is a browser-based interface to the molecular-weight atlas and to the evidence that accompanies it. It helps editors, reviewers, research-integrity staff and authors judge how much a western-blot band can establish about the identity of the protein it is claimed to show. For each claim it indicates where additional evidence is warranted and which evidence to request.

The Explorer is an evidence-prioritisation aid. A high audit priority, a flag or a missing piece of evidence does not establish that a band is misidentified, and none of its outputs is evidence of misconduct.

---

## Quick use: the essentials in one minute

> **Most common task: is "protein X in cell line Y, band at Z kDa" plausible?**
> 1. Open the Explorer online at https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/explorer/ (or run `python3 serve.py` in `docs/explorer` and go to `http://localhost:8000/`).
> 2. Click the **Sample check (cell line)** tab.
> 3. **Claimed protein:** type X and click the suggestion.
> 4. **Cell line:** type part of Y and select it.
> 5. **Band mass (kDa):** type Z, or leave the default.
> 6. Press **Check claim**.
> 7. Read the verdict at the top (**check this claim** or **not flagged**).
> 8. Copy the list under **What to ask for** at the bottom of the evidence profile.
>
> **Other tasks:**
> - **Is the band on an uncropped blot the claimed protein?** Use **Check a band**, then **Estimate the band mass from the ladder**. Load the blot image, click the markers and the band (or type `kDa distance` per marker), press **Estimate mass** and **Use … kDa as the band mass**, then choose the claimed protein. **Band position: consistent** or **outside ±10%** gives the answer (workflow B; worked example in section 5).
> - **Everything about one protein:** use **Look up a protein**, search, and click the row.
> - **Crowded mass regions:** use **Neighbourhoods**.
>
> **Remember:** a high priority describes the mass region, not the claim, and nothing in the Explorer is evidence of misconduct.

The rest of this guide gives step-by-step workflows, every input and option, and how to interpret each result.

---

## Contents

- [Quick use: the essentials in one minute](#quick-use-the-essentials-in-one-minute)
- [Step-by-step workflows](#step-by-step-workflows)
- [Quick reference: every input and where to enter it](#quick-reference-every-input-and-where-to-enter-it)
1. [Opening the Explorer](#1-opening-the-explorer)
2. [Page layout and datasets](#2-page-layout-and-datasets)
3. [Tab 1 – Look up a protein](#3-tab-1--look-up-a-protein)
4. [The evidence profile, line by line](#4-the-evidence-profile-line-by-line)
5. [Tab 2 – Check a band (molecular-weight query) and the ladder tool](#5-tab-2--check-a-band-molecular-weight-query-and-the-ladder-tool)
6. [Tab 3 – Sample check (cell line)](#6-tab-3--sample-check-cell-line)
7. [Tab 4 – Neighbourhoods](#7-tab-4--neighbourhoods)
8. [Tab 5 – About & limitations](#8-tab-5--about--limitations)
9. [Recommended workflows](#9-recommended-workflows)
10. [Interpreting the output](#10-interpreting-the-output)
11. [Definitions of the quantities shown](#11-definitions-of-the-quantities-shown)
12. [Data sources](#12-data-sources)
13. [Command-line equivalent](#13-command-line-equivalent)
14. [Downloading results](#14-downloading-results)
15. [Accessibility, privacy and offline use](#15-accessibility-privacy-and-offline-use)
16. [Troubleshooting](#16-troubleshooting)

---

## Step-by-step workflows

**Before you start**
1. Open the Explorer: online at https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/explorer/, or locally with `cd docs/explorer` and `python3 serve.py`, then `http://localhost:8000/`.
2. Leave the dataset (top of the page) at **Human – gel (apparent) mass** for human samples, or choose the species studied.

**A. Check a claimed band: "protein X in cell line Y, band at Z kDa"**
1. Open the **Sample check (cell line)** tab.
2. Type the protein in **Claimed protein** and click the matching suggestion.
3. Type part of the cell-line name in **Cell line** and choose the line from the list.
4. Enter the mass of the band seen on the blot in **Band mass (kDa)**, or leave the default, which is where the protein runs on SDS-PAGE.
5. Press **Check claim**.
6. Read the verdict at the top: **check this claim** or **not flagged**. Note any cell-line warning.
7. Scroll to the **Evidence profile** and read each line, in particular:
   - **Where it runs on SDS-PAGE:** does the band agree with the protein's gel mass?
   - **Antibody-evidence tier** and **Antibody availability:** is there an independently validated antibody, and is it the one used?
   - **Known fragments** and **Modifications and isoforms:** could they explain an unexpected band?
8. Copy the items under **What to ask for** into the request to the authors.

**B. Test a band on an uncropped blot against the claimed protein**

You need the full, uncropped image of the blot (or of the stained gel) that shows the molecular-weight marker lane and the lane with the band, and the masses of the marker bands (from the figure labels or the ladder's product sheet).
1. Open the **Check a band (MW query)** tab and expand **Estimate the band mass from the ladder**.
2. Enter the positions, in one of two ways:
   - **click on the image:** open **Measure the positions on a blot image**, choose the image file (it stays in your browser and is not uploaded), type the marker masses from top to bottom, click the centre of each marker band in that order, then the centre of the band (after the last marker the tool switches to the band of interest by itself); or
   - **type them:** one marker per line as `kDa distance` (distance from the top, in pixels, mm or Rf, the same unit throughout), and the distance of the band.
3. Press **Estimate mass**. Read the apparent mass and the two markers that bracket the band. If the tool warns that the band lies outside the ladder (an extrapolation) or that the straight-line check differs by more than 10%, treat the estimate with caution.
4. Press **Use … kDa as the band mass**. The band check lists the crowding at that mass and the 25 closest proteins, which are the proteins that could produce a band of this size.
5. Type the claimed protein in **Claimed protein** and click the suggestion. The band mass from the ladder is kept, and the section **Claimed protein against this band** shows the evidence profile of that protein at the band mass. Its first line, **Layers at a glance**, reads:
   - **Band position: consistent** when the band lies within 10% of a position where the protein runs (its gel mass measured by PUMBA, its predicted gel mass with the 80% prediction interval, or its theoretical mass);
   - **Band position: outside ±10%** otherwise, which makes the overall status **contradicted**: the band is unlikely to be this protein unless a known fragment, isoform or modification (listed further down the profile) explains the shift.
6. To weight the candidates by the cell line used and check that the protein is expressed there, take this mass to the **Sample check** (workflow A, step 4).

**C. Look up a protein before or during review**
1. Open **Look up a protein**, type a gene symbol, accession or name, and press **Search**.
2. Click the protein in the result table.
3. Read the masses (gel and theoretical), the antibody summary and the evidence profile. Below them are the neighbourhood totals, related proteins of similar mass and the 15 nearest proteins.

**D. Browse crowded mass regions**
1. Open **Neighbourhoods**.
2. Filter by priority or mass range, and click a column heading to sort.
3. Press **Download CSV** to save the table.

**Remember:** priority describes the mass region, not the claim, and no output of the Explorer is evidence of misconduct. The sections below explain every option in detail.

---

## Quick reference: every input and where to enter it

| Where (tab, field) | Input | Accepted values and format | Default | Effect |
|---|---|---|---|---|
| **Page header** – *Species / dataset* | Dataset | One of eight: Human – gel (apparent) mass; Human – theoretical mass; Mouse; Mouse – Swiss-Prot only; Cow; Chicken; Fruit fly; Budding yeast | Human – gel (apparent) mass | Sets the proteome and mass scale used in **Look up a protein**, **Check a band** and **Neighbourhoods** (the **Sample check** always uses human gel masses) |
| **Look up a protein** – *Gene symbol, UniProt accession or protein name* | Protein query | A gene symbol (`GAPDH`), synonym or former name (`p53`, `ERK1`), UniProt accession (`P04406`) or words from the protein name (`actin`); Greek letters as symbols or words (`β-actin`, `beta actin`); case-insensitive | – | Lists up to 50 matching proteins; press **Search** or Enter |
| **Look up a protein** – result table | Protein selection | Click a row, or select it with the keyboard and press Enter | – | Opens the protein view and evidence profile |
| **Check a band** – *Observed or claimed MW (kDa)* | Band mass | A number ≥ 0 in kDa; decimals allowed | 45.7 | Mass at which crowding and candidates are evaluated; press **Check band** or Enter |
| **Check a band** – *Sigma (kDa)* | Gaussian width | A number > 0 (minimum 0.05) in kDa | 1 | Width of the comparison used for the effective candidate number and the chart |
| **Check a band** – *Hard window delta (kDa)* | Window half-width | A number ≥ 0 in kDa | 2 | Half-width of the window in which nearby proteins are counted |
| **Check a band** – *Claimed protein (optional)* | Protein | As for the protein query; then click one of the suggestions | – | Enters the mass of the chosen protein and runs the band check; if a band mass was typed or taken from the ladder, keeps it and tests the band against the chosen protein (band-position test in the evidence profile) |
| **Check a band** – *Estimate the band mass from the ladder* – *Ladder bands* | Marker ladder | One marker per line: `kDa distance`, separated by a space, comma, semicolon or tab, for example `50 37`; distance measured from the top of the gel in mm, pixels or Rf (the same unit throughout); at least three bands | Example values shown in grey | Defines the semi-logarithmic calibration of the gel |
| **Check a band** – ladder tool – *Band of interest: distance* | Band position | A number in the same unit as the ladder distances | – | Gives the apparent mass (point-to-point) and a whole-ladder check; press **Estimate mass**, then **Use … kDa as the band mass** to transfer it |
| **Check a band** – ladder tool – *Measure the positions on a blot image* – *Blot or gel image* | Image file | PNG, JPEG, GIF or WebP of the uncropped blot or gel, including the marker lane; the image is displayed only in the browser and is not uploaded | – | Displays the image for clicking |
| **Check a band** – ladder tool – image helper – *Marker masses, top to bottom (kDa)* | Marker masses | Numbers separated by commas or spaces, in the order in which the markers appear from the top of the image (for example `250, 150, 100, 75, 50, 37, 25, 20`) | – | Assigns a mass to each click on a marker band |
| **Check a band** – ladder tool – image helper – image | Clicks | Click the centre of each marker band, top to bottom, then the band of interest; **Click marker bands** / **Click the band of interest** switch between the two, **Undo last click** and **Clear marks** correct mistakes | – | Fills *Ladder bands* and *Band of interest: distance* with pixel positions; then press **Estimate mass** |
| **Check a band** – *Chart from (kDa)* / *Chart to (kDa)* | Chart range | Numbers between 0 and 400 kDa | 0 to 150 | Zooms the crowding chart; **Reset 0-150** restores the default |
| **Sample check** – *Claimed protein* | Protein | A human gene symbol, accession or name; then click one of the suggestions | – | The protein whose expression is checked (required) |
| **Sample check** – *Cell line (type to filter)* | Filter text | Part of a cell-line name (`MCF`, `HeLa`, `Jurkat`) | – | Narrows the cell-line list |
| **Sample check** – cell-line list | Cell line | One of 1,206 Human Protein Atlas cell lines | HeLa | The line in which the claim was made |
| **Sample check** – *Band mass (kDa)* | Band mass | A number ≥ 0 in kDa | Where the protein runs on SDS-PAGE (gel mass) | Band tested against the masses and fragments of the protein, and centre of the expressed-candidate list; press **Check claim** |
| **Sample check** – *Sigma (kDa)* | Gaussian width | A number > 0 (minimum 0.05) in kDa | 1 | Width used for the expression-weighted candidates |
| **Neighbourhoods** – *Priority* | Class filter | All, High, Elevated or Routine | All | Restricts the neighbourhood table |
| **Neighbourhoods** – *From (kDa)* / *To (kDa)* | Mass range | Numbers in kDa (steps of 2) | Whole range | Restricts the neighbourhood table |
| **Neighbourhoods** – column headings | Sort order | Click a heading; click again to reverse | Ascending mass | Sorts the table |
| **Download CSV** buttons (Look up, Check a band, Neighbourhoods) | – | – | – | Save the table shown as a CSV file (section 14) |

The command-line tool takes the corresponding inputs as arguments (section 13).

---

## 1. Opening the Explorer

**Online.** The Explorer is published at
https://mrityunjayceglab.github.io/WBintegrityAtlas_ScientificReports/explorer/
(the site root, `docs/index.html`, redirects to it). No installation or account is required.

**Locally.** Browsers do not allow a page opened directly from disk (`file://`) to load its data files, so the folder must be served:

```bash
cd docs/explorer
python3 serve.py                     # all interfaces, port 8000
python3 serve.py --host 127.0.0.1    # this computer only
python3 serve.py --port 8080         # another port
# or: python3 -m http.server 8000
```

Then open `http://localhost:8000/` (or `http://<server-address>:<port>/` from another computer). If the server is behind a firewall, use an SSH tunnel: `ssh -L 8000:localhost:8000 user@server`, then open `http://localhost:8000/`.

If the page is opened from disk, a yellow notice, "Data could not be loaded", explains these steps.

---

## 2. Page layout and datasets

The page has a header with the **Species / dataset** selector, a banner stating that the Explorer is an evidence-prioritisation aid, and five tabs:

| Tab | Purpose |
|---|---|
| **Look up a protein** | Search the atlas and open the full evidence profile of one protein |
| **Check a band (MW query)** | Assess a band of a given mass: crowding, candidates, ladder calibration |
| **Sample check (cell line)** | Test a claimed protein against the cell line in which it was reported (human) |
| **Neighbourhoods** | Browse, filter, sort and export all 2-kDa neighbourhoods |
| **About & limitations** | Definitions, data sources and caveats |

### Datasets

| Dataset | Proteins | Mass used to build the neighbourhoods |
|---|---|---|
| **Human – gel (apparent) mass** (default) | 20,652 | Gel (SDS-PAGE) mass: measured by gel-slice mass spectrometry (PUMBA) for 7,648 proteins and predicted from sequence for the remainder |
| Human – theoretical mass | 20,652 | Sequence (theoretical) mass, as in the manuscript tables |
| Mouse | 21,853 | Theoretical mass; each protein also shows a gel mass, measured in NIH3T3 cells or transferred from the curated human orthologue (HCOP) |
| Mouse – Swiss-Prot only | 17,202 | Theoretical mass, reviewed entries only |
| Cow, chicken, fruit fly, budding yeast | 22,714 / 18,372 / 13,817 / 6,066 | Theoretical mass |

The default human dataset is recommended for bands observed on a gel, because a band is read at its migration position rather than at its sequence mass. The theoretical-mass dataset reproduces the manuscript tables.

Antibody evidence, protein existence, known fragments, modifications and isoforms, tissue expression and the sample check are available for human proteins. For the other species, the Explorer reports crowding, neighbourhoods and annotation tags.

Audit scores are relative to each proteome and should not be compared directly between species.

---

## 3. Tab 1 – Look up a protein

![Protein view](../images/explorer_protein_view.png)

### Searching
- **What to type:** a gene symbol (`GAPDH`), a synonym or former name (`p53`, `ERK1`), a UniProt accession (`P04406`), or words from the protein name (`actin`). Greek letters may be typed as symbols or words (`β-actin`, `beta actin`).
- **Running the search:** press **Search** or Enter.
- **Results:** up to 50 matches, in a table with these columns:
  - gene, accession and protein name;
  - mass (gel mass in the default human dataset, otherwise theoretical mass);
  - 2-kDa neighbourhood and its priority class (routine, elevated or high);
  - effective candidate number (ECN, σ = 1 kDa);
  - annotation tags (loading or compartment marker, signalling protein, protein family).
- **Download CSV** exports the result table.

### The protein view
Click a row, or select it with the keyboard and press Enter. The view shows:

- **Masses:** the gel (apparent) mass, labelled *measured (PUMBA)* or *predicted*, next to the theoretical mass, followed by the neighbourhood, its priority class and the ECN.
- **Observed SDS-PAGE mass:** the measured value and its percentage deviation from the theoretical mass, where available.
- **Annotation tags,** and the number of other proteins within ±2 kDa.
- **Antibodies (one-line summary):**
  - the number of catalogued antibodies (Antibodypedia) and the protein's rank among the proteins within ±10% of its mass;
  - the number of Antibody Registry records;
  - the number of western-blot-validated antibodies;
  - the antibody-evidence tier (T0–T4);
  - how many neighbours have antibodies;
  - the loading and compartment markers nearby.
- **Shared antigen or epitope sequences (one-line summary):** other proteins that share an identical sequence stretch with a known immunogen or epitope of this protein, with those of similar size highlighted.
- **Evidence profile:** described in section 4.
- **Neighbourhood totals:** N (proteins), M (markers), S (signalling proteins), F (distinct families), the audit-burden score with the points contributed by each term and the largest term (the main reason for the neighbourhood's priority class), and the marker genes of the neighbourhood.
- **Same-family proteins:** proteins with the same gene-symbol stem within ±20% of the mass. Paralogues are the most likely cross-reacting proteins for an antibody.
- **The 15 nearest proteins by mass,** with their mass difference and tags.

---

## 4. The evidence profile, line by line

The evidence profile describes a claim along separate lines of evidence instead of a single score. It appears in the protein view and, for a specific cell line and band, in the Sample check.

| Line | What it shows | How to use it |
|---|---|---|
| **Layers at a glance** | The overall status first (contradicted, unverified or consistent; see section 10), then one line per layer: the priority class of the mass neighbourhood with its largest score term, the band position (when a band mass is entered), the antibody-evidence tier, protein existence and, in the Sample check, which expression check flagged the claim | Shows which layer calls for further evidence; layers that do are in bold. The mass layer describes the neighbourhood, the other layers the protein or claim |
| **Mass crowding** | Neighbourhood and priority with the points contributed by each term of the audit-burden score (density, markers, signalling proteins, families) and the largest term, ECN (σ = 1 kDa), the number of other proteins within ±10% of the band, and a proportional ECN (σ = 3% of the mass) with its share of the proteome | Context only: most proteins lie in crowded regions, so crowding alone does not single out a claim |
| **Where it runs on SDS-PAGE** | The measured gel mass (PUMBA) and its deviation from the theoretical mass; the mass in each of the five measured cell lines (HCT116, HEK293, HeLa, K562, U2OS); reproducible additional bands. For unmeasured proteins, the predicted gel mass with its 80% range, labelled as a prediction | When a band mass is entered, the Explorer reports whether the band agrees, within ±10%, with the theoretical mass, the gel mass (or its predicted range) or an additional band. A band outside all of these warrants an explanation (modification, processing, isoform, gel percentage) |
| **Known fragments** | Catalogued cleavage fragments of at least 10 kDa (MEROPS, TopFIND, UniProt processed chains); proteins cleaved during apoptosis (PROTOMAP) | A lower band that matches a known fragment may be a genuine form of the claimed protein; the epitope location of the antibody then becomes relevant |
| **Protein existence** | The UniProt protein-existence level. PE2–PE4 proteins ("missing proteins") lack protein-level evidence | A blot claiming a missing protein depends entirely on antibody specificity, which should be shown directly |
| **Shared antigen or epitope sequence** | Proteins sharing an identical eight-residue stretch with a Human Protein Atlas antigen or an IEDB epitope of the protein; those within ±10% of the band in bold | Potential, not demonstrated, cross-reactivity; relevant when the antibody's immunogen is known |
| **Tissue expression (RNA)** | The number of the 51 Human Protein Atlas tissues in which the gene is detected, and the three highest; a note when expression is restricted | A claim in a tissue where the gene is not detected warrants evidence that the protein is present |
| **Antibody-evidence tier** | T0, no antibody catalogued; T1, catalogued only; T2, tested for western blotting without support; T3, a band at the predicted size in Human Protein Atlas testing; T4, independent validation (Human Protein Atlas enhanced validation or a supportive YCharOS knockout test). Followed by a short explanation of why antibody evidence matters | Applies to the protein, not to the antibody used in a given study. Only about 1.8% of human proteins reach T4, so for most proteins specificity must be shown in the study itself |
| **Modifications and isoforms (detected only)** | Experimentally supported modification sites by class; isoforms with distinguishing mass-spectrometric peptides (PeptideAtlas) and their masses | Explains legitimate shifts: N-glycosylation and ubiquitination tend to make a band run heavier. Forms supported only by annotation are not shown |
| **Antibody availability** | Catalogued antibodies and rank among neighbours; western-blot-validated antibodies (Human Protein Atlas, YCharOS, ENCODE, Protein Capture Reagents Program) with examples; how many neighbours have antibodies; markers and the most antibody-rich proteins nearby. If Antibodypedia lists none: the Antibody Registry, Human Protein Atlas, CPTC and ABCD | Compare the antibody named in the paper (RRID, supplier, catalogue number) with the validated antibodies listed. Antibody-rich neighbours and loading controls are the blots most readily available in a laboratory |
| **Independent antibody evidence** | Human Protein Atlas western-blot verification (x of y antibodies) and YCharOS knockout calls (supportive, limited, not supportive) | Check whether the antibody used is among the supportive ones. Vendor datasheet images are not used as evidence |
| **Sample context** | Empty in the protein view (refers to the Sample check); filled in the Sample check | See section 6 |
| **What to ask for** | Specific requests in bold, derived from the lines above; then the standard requests: the uncropped blot with molecular-weight ladder, the band mass labelled on the figure, the antibody supplier, catalogue or clone number and RRID, a specificity control (knockout/knockdown or orthogonal method) with positive and negative control lysates, and the number of independent replicates | Can be copied into a request to the authors |


### How the predicted gel masses are obtained

Gel masses measured by PUMBA (gel-slice mass spectrometry) exist for 7,648 human proteins. For the others, the Explorer shows a predicted gel mass, made as follows.

- **What is predicted:** the migration shift, log2(gel mass / theoretical mass), so every prediction stays anchored to the protein's own sequence mass.
- **Model 1, gradient boosting** on 17 features of each protein:
  - mass and hydropathy (GRAVY);
  - isoelectric point and amino-acid composition;
  - disorder-promoting residues;
  - signal, transit and propeptides;
  - glycosylation sites and lipidation;
  - membrane topology and secretion.
- **Model 2, a neural network** that reads the ESM-2 protein language model's 480-number summary of the whole sequence, together with the same 17 features.
- **Deployed prediction:** the average of the two models, shown with an 80% range (in cross-validation, the measured mass fell inside this range for 80% of proteins) and always labelled *predicted*.
- **Validation:** five-fold cross-validation, with related genes (same gene-symbol stem) kept in the same fold so that paralogues cannot leak between training and test. Proteins predicted within 10% of their measured gel mass: 63% with the theoretical mass, 80% with gradient boosting and 84% with the combined model.

Measured masses are always used where they exist. The full procedure is given in Supplementary Methods S8 of the manuscript (Additional file 7), and the code is `revision_R1/35_neural_migration_model.py`.

---

## 5. Tab 2 – Check a band (molecular-weight query) and the ladder tool

![Band check](../images/explorer_band_check.png)

### Inputs
- **Observed or claimed MW (kDa):** the mass of the band.
- **Sigma (kDa):** the width of the Gaussian comparison used for the ECN (default 1 kDa).
- **Hard window delta (kDa):** the half-width of the window used to count nearby proteins (default ±2 kDa).
- **Claimed protein (optional):** type a name, then click a suggestion. If no band mass has been typed or taken from the ladder, the protein's own mass is entered and the check runs at that mass. If a band mass was typed or taken from the ladder, it is kept and the band is tested against the chosen protein (section **Claimed protein against this band**; see the worked example below).

### Ladder tool: estimating the band mass from an uncropped blot
Open **"Estimate the band mass from the ladder"**:
1. Enter each marker band on its own line as `kDa distance`. The distance is measured from the top of the gel, in mm, pixels or Rf, for example `50 37`.
2. Enter the distance of the band of interest.
3. Press **Estimate mass**. The tool reports:
   - **the apparent mass**, interpolated on a semi-logarithmic scale between the two marker bands that bracket the band (point-to-point calibration, as in common gel-analysis software);
   - **the bracketing markers**, for example "between 50 and 37 kDa";
   - **a straight-line fit** of log10(kDa) against distance through all markers, with its R², as a check.

   It warns when the band lies outside the ladder range, where the estimate is an extrapolation, and when the two estimates differ by more than 10%. In that case the point-to-point value is the more reliable one, because real ladders are curved on a semi-logarithmic scale.
4. **Use … kDa as the band mass** transfers the point-to-point estimate to the band check.

The estimate is valid within one gel only. Pre-stained ladders can run differently from unstained proteins, and the gel system and acrylamide percentage affect migration.

### Accuracy of the ladder tool

The method was tested on 14 openly licensed western blots with labelled marker ladders: seven YCharOS antibody characterisation reports and seven Human Protein Atlas blots, comprising 97 marker positions and 14 target bands. The images, measured positions, licences and sources are in `revision_R1/public_data/ladder_test/`.

| Test | Point-to-point (used by the tool) | Single straight line through all markers |
|---|---|---|
| Each interior marker predicted from the other markers of its blot (69 predictions): median error | 2.9% | 10.7% |
| … predictions within 10% | 80% | 48% |
| Human Protein Atlas target bands: median difference from the size estimated by the Human Protein Atlas | 2.8% | 15.4% |
| YCharOS target bands: median difference from the predicted size stated in the report | 3.5% | 11.7% |

The browser calculation reproduces an independent Python implementation on all 14 blots. Differences of 10–20% from the *theoretical* mass are expected for some proteins, because they migrate anomalously: in this set NR3C1, HSP90AA1 and MSH2 run 10–20% above their sequence mass.

**Trying it yourself.** Each image in `revision_R1/public_data/ladder_test/images/` can be loaded into **Measure the positions on a blot image**. Type the marker masses listed for it in `revision_R1/public_data/ladder_test/README.md`, then click the marker bands and the target band. That README also gives, for each image, ready-to-paste `kDa distance` lines and the expected result, and the `overlays/` folder shows where each band was measured.

### Measuring positions on a blot image

Positions can also be read directly from an image of the blot instead of being measured in another program:
1. Open **Measure the positions on a blot image (optional)** inside the ladder tool.
2. Choose the image file. It is displayed only in the browser; nothing is uploaded.
3. Type the marker masses in the order in which they appear from the top of the image, using the ladder product sheet.
4. Click the centre of each marker band, from top to bottom. Each click draws a labelled blue line.
5. Click the band of interest, which is marked with a red dashed line.
6. Press **Estimate mass**.

The distances are pixel positions from the top of the image, so any image resolution can be used. Use the original, uncropped image, because cropping or rescaling between the ladder and the sample lanes would invalidate the calibration. Use **Undo last click** or **Clear marks** to correct a click.

### Worked example: is the band on an uncropped blot the claimed protein?

This example uses image 09 of the test set, a Human Protein Atlas blot of pyruvate kinase (PKM; antibody CAB019421), in `revision_R1/public_data/ladder_test/images/09_PKM_HPA_CAB019421.jpg`. The overlay `revision_R1/public_data/ladder_test/overlays/` shows where each band was measured.
1. Open **Check a band (MW query)**, expand **Estimate the band mass from the ladder** and then **Measure the positions on a blot image**, and choose the image.
2. In **Marker masses, top to bottom (kDa)**, type `250, 130, 95, 72, 55, 36, 28, 17, 11`.
3. Click the nine marker bands from top to bottom, then the strong band in the sample lanes. (Instead of clicking, the positions can be pasted: the ladder lines `250 30.6`, `130 56.3`, `95 84.2`, `72 110.6`, `55 143.2`, `36 199.9`, `28 236`, `17 318.6`, `11 376` and the band distance `132.6`.)
4. Press **Estimate mass**. The band is estimated at **60.0 kDa**, between the 72- and 55-kDa markers; the Human Protein Atlas reports 58 kDa and the sequence mass of PKM is 57.9 kDa. The straight line through all markers gives 70.9 kDa, and the tool warns about the difference: the point-to-point value is the one to use.

   ![Ladder tool with the PKM blot: blue lines mark the clicked marker bands, the red dashed line the band of interest](../images/explorer_ladder_tool.png)

5. Press **Use 60.0 kDa as the band mass**.
6. In **Claimed protein**, type `PKM` and click the suggestion. **Layers at a glance** reads **Band position: consistent**.
7. Now choose `GAPDH` as the claimed protein instead. The band mass stays at 60.0 kDa, and the profile reads **Band position: outside ±10%** and **Overall: contradicted**, because GAPDH runs at about 37 kDa (gel mass 37.0 kDa, theoretical 36.1 kDa). A figure that labelled this band as GAPDH would warrant a request for the specificity evidence listed under **What to ask for**.

   ![Claimed protein PKM against the 60.0-kDa band: band position consistent](../images/explorer_claim_PKM.png)

   ![Claimed protein GAPDH against the same band: band position outside ±10%, overall status contradicted](../images/explorer_claim_GAPDH.png)


Clicks a few pixels away from these positions move the estimate by about 0.5 kDa per pixel (58.6–61.5 kDa for ±3 pixels), which does not change either conclusion. The other 13 images, with their marker masses and reference results, are listed in `revision_R1/public_data/ladder_test/README.md`.

### Output of Check band
- **Summary tiles:**
  - neighbourhood and priority class;
  - N / M / S / F;
  - audit-burden score;
  - the largest term of the score (protein density, common markers, signalling proteins or protein families);
  - ECN at the band mass;
  - the number of proteins within ±delta;
  - the number of proteins within ±10% (proportional window);
  - the proportional ECN (σ = 3% of the mass).
- **Plain-language interpretation,** including the common loading and compartment markers that run at this mass. It also explains how the three counts differ:
  - N is the count in the fixed 2-kDa neighbourhood;
  - the ±delta count uses a window centred on the band;
  - the ECN is a smooth, entropy-based count.
- **ECN landscape:** a chart of crowding along the mass axis.
  - The band is marked by a dashed line and its neighbourhood is shaded.
  - Use **Chart from / to** to zoom (0–400 kDa) and **Reset 0–150** to restore the default view.
- **Closest proteins by mass:** the 25 nearest proteins, with their mass difference and marker, signalling and family flags. **Download CSV** exports the table.

The proportional measures (±10%, σ = 3%) use a tolerance that grows with mass, which matches how gels resolve proteins. For a claim in a specific cell line, use the Sample check, which weights the candidates by their expression.

---

## 6. Tab 3 – Sample check (cell line)

![Sample check](../images/explorer_sample_check.png)

The Sample check asks two questions:
- whether the claimed protein is expressed in the cell line used;
- which proteins expressed in that line could give a band at the observed mass.

It always uses the human gel-mass data, whichever species is selected in the header.

### Inputs
- **Claimed protein:** type a name, then click a suggestion.
- **Cell line:** 1,206 Human Protein Atlas cell lines. Type in the filter box ("MCF", "HeLa", "Jurkat") to narrow the list. HeLa is preselected, so choose the line actually used. Some lines appear under more than one name (for example JURKAT and Jurkat E6.1).
- **Band mass (kDa):** defaults to where the protein runs on SDS-PAGE. Enter the mass of the band actually observed if it differs.
- **Sigma (kDa):** the width of the Gaussian comparison (default 1 kDa).

Press **Check claim**.

### Output
1. **Cell-line notes (Cellosaurus).**
   - A line registered as *misidentified or contaminated* triggers a warning and a recommendation to request authentication (STR profile).
   - A *misclassified* line (correct cells, incorrect tumour type) is identified as not affecting expression.

   These notes concern the cell line, not the blot or the authors.
2. **RNA check:**
   - the RNA level of the claimed gene in the line (nTPM) and its percentile among all lines;
   - the **implausibility score**, from a logistic model trained on 230 published claims of proteins in cell lines that cannot express them. Its leave-one-protein-out AUC is 0.84, and its threshold flags 10% of claims in unselected lines;
   - the **neural expected-expression check**, a denoising autoencoder trained on cell-line transcriptomes without any claims. It predicts the level expected in this line from the rest of its transcriptome and flags a claim when the observed level is well below that expectation.

   The verdict reads either "**check this claim**", with the check that raised the flag (both checks, the trained score only, or the neural check only), or "not flagged". A note is added when RNA is low but typical for that protein.
3. **Protein-level second check (ProCan, 947 cell lines, 669 of them matched to Human Protein Atlas lines):** whether the protein was quantified in the proteome of that line. Mass spectrometry does not detect many low-abundance proteins, so this check supplements the RNA check rather than replacing it.
4. **Band-mass note,** when the band entered differs by more than 10% from where the protein runs.
5. **Proteins expressed in this line that could give a band at this mass:**
   - the ECN of the whole proteome against the ECN weighted by expression in the line;
   - the number of expressed proteins nearby;
   - the ten main candidates, with their nTPM and share of the weight.

   The claimed protein itself is excluded.
6. **The full evidence profile** (section 4):
   - **Sample context** is filled in;
   - the band entered is tested against the theoretical, gel and additional-band masses and the known fragments;
   - if the line is one of the five PUMBA lines, its measured gel mass is shown in bold.

RNA abundance does not always reflect protein abundance, and the absence of a flag does not establish that a claim is correct. For example, inactivating mutations that leave the RNA intact are not detected.

---

## 7. Tab 4 – Neighbourhoods

- **The table:** all 2-kDa neighbourhoods of the selected dataset, with these columns:
  - range (kDa);
  - N (proteins);
  - M (loading and compartment markers);
  - S (signalling proteins);
  - F (distinct audit-relevant families);
  - audit-burden score;
  - priority class;
  - for the two human datasets, the number of proteins in each antibody-evidence tier, T0 to T4 (T0, no antibody catalogued and none tested for western blot; T1, antibodies catalogued but none tested for western blot; T2, tested without support; T3, supported for western blot at the predicted size by the Human Protein Atlas; T4, independently validated by Human Protein Atlas enhanced validation or a YCharOS knockout test). The five counts add up to N; hover over a heading for its definition;
  - marker genes.
- **Filters:** by priority, and by mass range (From / To, kDa).
- **Sorting:** click a column heading; click again to reverse the order.
- **Download CSV:** exports the filtered table, including the tier counts for human.

---

## 8. Tab 5 – About & limitations

This tab summarises:
- what the tool is and what it is not;
- the definitions of the quantities shown (section 11);
- the data sources;
- why antibody evidence matters;
- the sample check, gel masses, evidence profile, proportional tolerance and ladder tool;
- the caveats.

---

## 9. Recommended workflows

**A. A specific claim: protein X in cell line Y, band at Z kDa.**
1. **Sample check:**
   - enter X;
   - select Y;
   - enter Z, or estimate it first with the ladder tool in tab 2.
2. **Read the verdict,** then the evidence profile:
   - does the band agree with where X runs?
   - is there a validated antibody, and is it the one used?
   - could a known fragment, isoform or modification explain an unexpected band?
3. **Copy the items under "What to ask for"** into the request to the authors.

**B. An unlabelled or unexpected band on an uncropped blot.**
1. **Check a band:** estimate the mass with the ladder tool, then press **Use … kDa as the band mass**.
2. **Review** the closest proteins and the markers at this mass. For a sample of known origin, repeat the analysis in the Sample check to weight candidates by expression.

**C. Background on a protein before review.**
1. **Look up a protein:** open its profile.
2. **Note** where it runs, its antibody-evidence tier and validated antibodies, its known fragments and isoforms, and whether it is a missing protein.

**D. Fractionated samples.**
The whole-proteome counts overstate crowding for a single compartment, so compartment-specific candidate lists are more appropriate. The atlas scripts accept restricted protein pools; see Additional file 7 of the manuscript, compartment-aware example.

---

## 10. Interpreting the output

### Why a neighbourhood is high priority

The priority class is a count, not the output of a trained model. Each 2-kDa neighbourhood scores points for its proteins (0.05 each, at most 20 points), common loading and compartment markers (5 each), signalling proteins (1.5 each) and distinct protein families (0.75 each); the top 10% of scores are high priority and the next 15% elevated. The protein view and the band query show the points of each term and the largest one.

Crowding has a biological cause. Proteins of one family share a domain architecture and therefore a similar length and mass, so large families accumulate in particular neighbourhoods. Each neighbourhood view lists its largest UniProt protein families:

| Neighbourhood | Largest families | Largest score term |
|---|---|---|
| 12–16 kDa | histones H2A, H2B and H3; GAGE family | protein density |
| 20–26 kDa | small GTPases (Ras, Rab, Rho; median 23.5 kDa) | signalling proteins (22–24 kDa) or density |
| 34–36 kDa | class A G-protein-coupled receptors: 340 of 884 proteins, 329 of them olfactory receptors | signalling proteins |
| 40–44 kDa | G-protein-coupled receptors, protein kinases (including MAP kinases), G-alpha subunits, actins | signalling proteins |
| 48–50 kDa | tubulins (five markers), FAM90 and zinc-finger proteins | common markers |
| 54–72 kDa | Krüppel C2H2 zinc-finger proteins, protein kinases, cytochromes P450 | signalling proteins or density |

On the gel-mass scale most olfactory receptors are predicted to run faster (around 24–26 kDa), which is why the crowding maximum moves.

### How to combine the layers when they seem to disagree

The layers answer different questions, so they do not contradict each other:

- **mass priority** (routine, elevated, high): how many proteins could give a band of this size;
- **antibody tier** (T0–T4; antibody evidence only): whether an antibody has been shown to distinguish the claimed protein from them;
- **Sample check** (cell line): whether the protein can be present at all.

| | Antibody T3–T4 (supported or validated) | Antibody T0–T2 (no supported antibody) |
|---|---|---|
| **High or elevated priority** | Crowding is covered by antibody evidence: check that the antibody used is the validated one (RRID, catalogue number) | A specificity control (knockout, knockdown or orthogonal method) is most needed |
| **Routine priority** | Lowest concern from these two layers | Few proteins of similar mass, but the antibody is unproven: ask how it was validated |

A flag from the Sample check calls for evidence that the cell line expresses the protein, whatever the other two layers show.

### Overall status

The evidence profile opens with an overall status, a decision table rather than a score:

| Status | When | What it means |
|---|---|---|
| **Contradicted** | the band lies outside the expected position of the claimed protein (±10% of its theoretical or gel mass, or outside the 80% range of a predicted gel mass), or the Sample check flags the claim | the claim contradicts what is known about the protein or the sample: ask for evidence that resolves the contradiction |
| **Unverified** | otherwise, the protein has no antibody supported for western blotting (T0–T2) or no protein-level evidence (PE2–PE4) | nothing contradicts the claim, but the antibody or the protein itself is unproven: ask for a specificity control |
| **Consistent** | otherwise | no layer calls for specific evidence; the standard items (uncropped blot with ladder, antibody identifiers, controls) still apply |

In tests, each set was evaluated in its own way: 25 of 38 documented relabelling pairs were contradicted when the band was placed at the gel mass of the documented source; 74% of published claims of proteins in cell lines that cannot express them were contradicted by the expression checks; and 15% of simulated unselected claims (literature-weighted proteins in randomly chosen cell lines, band at the expected position) were contradicted, a workload estimate rather than a false-positive rate. Molecular-weight crowding does not change the status: it identifies the alternative proteins and the neighbourhoods in which a specificity control is most informative. Further evidence is warranted whenever any layer calls for it; the evidence profile marks those layers in bold under "Layers at a glance".

- **Priority describes the mass region, not the claim.** More than 90% of human proteins lie in elevated- or high-priority neighbourhoods, so a high priority is expected for most blots.
- **The sample check is the most informative step.** In the analyses reported in the manuscript:
  - RNA of the claimed gene was below 1 nTPM for 40% of the documented claims but for 9% of claims for the same proteins in other cell lines, whereas 75% of the documented claims and 67% of all proteins lie in high-priority neighbourhoods;
  - the expression checks flagged 171 of the 230 documented claims (18 of 25 combinations); losses that leave the RNA in place, such as BAX in Jurkat cells, are shown from Cellosaurus instead.
- **Reading the two scores.** The implausibility score runs from 0 to 1 and a higher value is less plausible (flag at 0.72 or above); the observed/expected ratio compares the measured RNA with the level expected from the rest of the line's transcriptome, and a lower value is less plausible (flag below 0.46).
- **Antibody evidence explains why a band may come from another protein.** In knockout tests of 602 antibodies, 13% gave a band of the expected size that came from another protein.
- **Lines of evidence are kept separate.** They are not combined into one score, and none of them is evidence of misconduct.
- **Predictions are labelled.** Predicted gel masses come with an 80% range, and positions on any gel depend on its system and calibration.

---

## 11. Definitions of the quantities shown

Every threshold and decision rule that the Explorer applies (priority percentiles, mass tolerances, antibody tiers, expression cut-offs, flag thresholds and the ladder warning) is listed in one table in the manuscript's Additional file 7, Supplementary Methods S15 ('Thresholds and decision rules').

- **Gaussian compatibility weight** of protein *j* for a band at mass *q*:
  *w*ⱼ = exp(−½((*M*ⱼ − *q*)/σ)²), using proteins with |*M*ⱼ − *q*| ≤ 4σ; *p*ⱼ = *w*ⱼ / Σ*w*.
- **Effective candidate number (ECN)** = exp(*H*), where *H* = −Σ *p*ⱼ ln *p*ⱼ. It is the number of equally compatible proteins that would give the same uncertainty, which is a measure of theoretical compatibility rather than the number of proteins expressed or detected.
- **Proportional ECN:** the same calculation on ln(mass) with σ equal to 3% of the mass.
- **Hard-window count:** the number of proteins with |*M*ⱼ − *q*| ≤ δ (default δ = 2 kDa).
- **Audit-burden score** of a 2-kDa neighbourhood = 0.05 × min(*N*, 400) + 5.0 × *M* + 1.5 × *S* + 0.75 × *F*, where:
  - *N* is the number of proteins;
  - *M* is the number of loading and compartment markers;
  - *S* is the number of signalling proteins;
  - *F* is the number of distinct audit-relevant families.
- **Priority classes:**
  - *high*, the top 10% of neighbourhood scores within the proteome;
  - *elevated*, the next 15%;
  - *routine*, the remainder.

---

## 12. Data sources

| Resource | Data | Used in |
|---|---|---|
| UniProt reference proteomes | sequences, theoretical masses, annotations | all tabs |
| UniProt features | protein existence (PE), processed chains, experimental modification sites | evidence profile |
| PUMBA (gel-slice LC-MS/MS; PRIDE PXD026750) | measured gel masses per cell line; additional bands | gel-mass dataset, evidence profile |
| Migration model (gradient boosting with an ESM-2 protein-language-model network) | predicted gel masses with 80% range | gel-mass dataset |
| PeptideAtlas | isoforms with distinguishing peptides | evidence profile |
| MEROPS, TopFIND, PROTOMAP | cleavage fragments | evidence profile |
| Human Protein Atlas | cell-line RNA (1,206 lines), tissue RNA (51 tissues), antibody verification and enhanced validation, antigen sequences | Sample check, evidence profile |
| ProCan-DepMapSanger | protein-level detection (669 cell lines matched to the Human Protein Atlas) | Sample check |
| Cellosaurus | misidentified, contaminated and misclassified cell lines | Sample check |
| Antibodypedia, Antibody Registry, CPTC, ABCD | catalogued antibodies | evidence profile |
| YCharOS, ENCODE, Protein Capture Reagents Program | independent antibody characterisations | evidence profile |
| IEDB | linear B-cell epitopes | evidence profile |

Versions, sizes and checksums are listed in the repository README and in Supplementary Table S3 of the manuscript (Additional file 6).

---

## 13. Command-line equivalent

`wb_check_claim.py`, at the repository root, produces the same evidence profile in a terminal:

```bash
python3 wb_check_claim.py CASP3 MCF-7                 # claimed protein and cell line
python3 wb_check_claim.py CASP3 MCF-7 --mw 32         # with the observed band mass (kDa)
python3 wb_check_claim.py GAPDH HeLa --procan         # add the protein-level (ProCan) check
python3 wb_check_claim.py ALB --tissue liver          # RNA level in a tissue and same-size proteins there
python3 wb_check_claim.py TP53 HeLa --mass theoretical    # use theoretical instead of gel masses
python3 wb_check_claim.py --list-lines                # list the available cell lines
```

Further options:
- `--sigma` sets the Gaussian width (default 1 kDa);
- `--top` sets the number of candidates listed (default 10).

`outdated/wb_rank_sources.py <GENE>` (superseded, kept for reference) gives an exploratory ranking of proteins that could have been the source of a band relabelled as the given protein.

---

## 14. Downloading results

| Tab | File |
|---|---|
| Look up a protein | `wb_atlas_lookup_<dataset>.csv` (search results) |
| Check a band | `wb_atlas_query_<dataset>.csv` (the 25 closest proteins) |
| Neighbourhoods | `wb_atlas_neighbourhoods_<dataset>.csv` (filtered table) |

---

## 15. Accessibility, privacy and offline use

- **Static page:**
  - no tracking and no external requests;
  - nothing typed into the page leaves the browser;
  - once loaded, it works without a network connection.
- **Keyboard:**
  - tabs can be selected with the arrow keys, Home and End;
  - result rows open with Enter;
  - the band query runs with Enter in its input fields.
- **Accessibility:** charts have text captions, and priority classes are given as text as well as colour.

---

## 16. Troubleshooting

| Symptom | Cause and remedy |
|---|---|
| "Data could not be loaded" | The page was opened from disk; serve the folder (section 1) |
| A protein is not found | Try the gene symbol or the UniProt accession; check that the intended species is selected |
| The cell line is not in the list | Type part of the name in the filter box; some lines are listed under alternative names |
| The Sample check gives "no RNA data" | The gene is not measured in the Human Protein Atlas cell-line data; the expression check is unavailable for it |
| Gel masses differ from your gel | Positions depend on the gel system, percentage and ladder; use the ladder tool on the uncropped blot, and treat the gel masses as approximate |
