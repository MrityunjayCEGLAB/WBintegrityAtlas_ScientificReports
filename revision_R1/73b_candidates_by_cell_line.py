"""Step 73b: candidate proteins for every cell line, and the distribution of both expression scores in each line separately.

For each of the 1,206 Human Protein Atlas cell lines, this step lists the proteins whose detection in that line would be flagged by the sample check:
  <line>_RNA_only.tsv          flagged by the expression checks alone: implausibility score >= 0.72 (claim-plausibility model, HIGHER = less
                               plausible) or observed/expected RNA ratio < 0.46 (denoising autoencoder, LOWER = less plausible);
  <line>_RNA_and_genetic.tsv   the same proteins plus those with a biallelic truncating variant or deletion of the gene recorded in Cellosaurus
                               for the line (the genetic check of the Explorer), with the recorded variants;
  <line>_histograms.png        histograms of the two scores over all proteins of that line, with the flag thresholds, any documented claim and any
                               absence confirmed by the literature check of step 73.
A flag marks a claim for which evidence of expression is worth requesting; it is not proof that the protein is absent (reference RNA data describe
untreated cells). The 20 cell lines of the documented claims (S. David, preprint) are drawn together as Figure S7.9 of Additional file 3, and the 7 further lines
with an absence confirmed by the literature check as Figure S7.10.

Inputs: results/73_sample_check_pairs/all_pairs_part1-4.tsv.gz, cellosaurus_truncating_variants_hpa_lines.tsv, documented_combinations.tsv (step 73),
docs/explorer/data/human_apparent.json (protein names), docs/explorer/data/celllines/meta.json (thresholds).
Outputs: results/73_sample_check_pairs/candidates_by_cell_line/ (one folder per cell line, 00_index_of_cell_lines.tsv, README.md),
candidates_well_studied_proteins_RNA_only.tsv and candidates_well_studied_proteins_RNA_and_genetic.tsv (all lines, proteins with >= 1,000 PubMed articles),
results/73_sample_check_pairs/Figure_S7_9_sample_check_by_cell_line.png, Figure_S7_10_sample_check_new_cases.png and summary_by_cell_line.json.
"""
import sys, json, re, gzip; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from concurrent.futures import ProcessPoolExecutor
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
try:
    import figstyle                                   # house figure style (not distributed with the repository)
except ImportError:
    class figstyle:
        BLUE, GREEN, RED = "#1f77b4", "#2ca02c", "#d62728"
        use = staticmethod(lambda: None)

IN = RES / "73_sample_check_pairs"; OUT = IN / "candidates_by_cell_line"; OUT.mkdir(parents=True, exist_ok=True)
DD = GH / "docs/explorer/data"
meta = json.loads((DD / "celllines/meta.json").read_text()); LINES = meta["lines"]
T_S = float(meta["model"]["flag_threshold"]); T_R = 2 ** float(meta["nn_expected"]["threshold_residual_log2"])
H = json.loads((DD / "human_apparent.json").read_text())["p"]; NAME = dict(zip(H["acc"], H["name"]))
safe = lambda s: re.sub(r"[^A-Za-z0-9.+-]+", "_", s).strip("_")

cols = ["gene", "accession", "cell_line", "observed_nTPM", "expected_nTPM", "observed_over_expected", "implausibility_score", "flag_score", "flag_ratio"]
A = pd.concat([pd.read_csv(p, sep="\t", usecols=cols, dtype={"gene": "category", "accession": "category", "cell_line": "category"})
               for p in sorted(IN.glob("all_pairs_part*.tsv.gz"))], ignore_index=True)
A["flag_score"] = A.flag_score.astype(bool); A["flag_ratio"] = A.flag_ratio.astype(bool)
print("pairs", len(A))
V = pd.read_csv(IN / "cellosaurus_truncating_variants_hpa_lines.tsv", sep="\t")
DOC = pd.read_csv(IN / "documented_combinations.tsv", sep="\t")
DOCK = {(g, l): int(n) for g, l, n in zip(DOC.gene, DOC.cell_line, DOC.documented_claims)}
GACC = dict(zip(A.gene.astype(str), A.accession.astype(str)))
HACC = {g: a for g, a in zip(H["gene"], H["acc"]) if g}
with gzip.open(REV / "inputs/ncbi_gene/gene2pubmed.gz", "rt") as f:            # PubMed articles per gene (as in step 73), to help prioritise
    g2p = pd.read_csv(f, sep="\t", usecols=[0, 1], names=["tax", "gid"], header=0)
g2p = g2p[g2p.tax == 9606].gid.value_counts()
with gzip.open(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", "rt") as f:
    gi_ = pd.read_csv(f, sep="\t", usecols=[1, 2]); gi_.columns = ["gid", "sym"]
NPUB = gi_.assign(n=gi_.gid.map(g2p).fillna(0)).groupby("sym").n.max().astype(int).to_dict()

LIT = {}
_lf = RES.parent / "notes/sample_check_literature/literature_check_top40.tsv"
if not _lf.exists(): _lf = IN / "literature_check_top40.tsv"
if _lf.exists():
    _L = pd.read_csv(_lf, sep="\t")
    for (g, l), d in _L.groupby(["gene", "cell_line"], sort=False):
        src = " || ".join(f"{c} [{i}]: \"{q}\"" for c, i, q in zip(d.citation, d.pmid_or_pmcid.astype(str), d.verbatim_quote.astype(str)))
        LIT[(g, l)] = (d.classification.iloc[0], src)
# pairs outside the documented claims whose absence the literature check confirmed: protein-level evidence (solid) or another published statement (dashed)
LIT_PROTEIN = {k for k, v in LIT.items() if v[0] == "absence confirmed (protein)"}
LIT_STATED = {k for k, v in LIT.items() if v[0] in ("absence stated (assay not specified or indirect)", "absence/low confirmed (RNA or genetic only)")}
LITC = figstyle.ORANGE if hasattr(figstyle, "ORANGE") else "#ff7f0e"
COMMON = ["HeLa", "HEK293", "MCF-7", "A-549", "Hep-G2", "JURKAT", "PC-3", "LNCaP", "HCT 116", "SH-SY5Y", "U2OS", "K-562", "THP-1", "MDA-MB-231",
          "HL-60", "U-87MG ATCC", "CACO-2", "HT-29", "A-431", "SK-BR-3", "DU145", "U-937", "Calu-3", "MOLT-4", "RPMI-8226", "HUVEC/TERT2"]     # as in step 73
OUTCOLS = ["rank", "gene", "protein_name", "uniprot", "implausibility_score", "score_flag", "observed_nTPM", "expected_nTPM", "observed_over_expected",
           "ratio_flag", "pubmed_articles", "documented_claims", "literature_check", "literature_sources_verbatim"]


def tables(line, d):
    """d: all pairs of one line (proteins with RNA data). Returns the two candidate tables and the line's counts."""
    d = d.assign(gene=d.gene.astype(str), uniprot=d.accession.astype(str))
    d["protein_name"] = d.uniprot.map(NAME).fillna("")
    d["documented_claims"] = [DOCK.get((g, line), 0) for g in d.gene]
    d["pubmed_articles"] = [NPUB.get(g, 0) for g in d.gene]
    v = V[V.line == line].set_index("gene")
    d["cellosaurus_truncating_variants"] = d.gene.map(v.variants).fillna("")
    d["genetic_flag"] = d.gene.isin(set(v.index[v.biallelic.astype(bool)]))
    extra = [g for g in v.index[v.biallelic.astype(bool)] if g not in set(d.gene)]       # genetic records of genes without RNA data
    if extra:
        e = pd.DataFrame(dict(gene=extra, uniprot=[HACC.get(g, GACC.get(g, "")) for g in extra]))
        e["protein_name"] = e.uniprot.map(NAME).fillna(""); e["documented_claims"] = [DOCK.get((g, line), 0) for g in extra]; e["pubmed_articles"] = [NPUB.get(g, 0) for g in extra]
        e["cellosaurus_truncating_variants"] = list(v.loc[extra, "variants"]); e["genetic_flag"] = True
        e["flag_score"] = False; e["flag_ratio"] = False
        d = pd.concat([d, e], ignore_index=True)
    d["literature_check"] = [LIT.get((g, line), ("", ""))[0] for g in d.gene]
    d["literature_sources_verbatim"] = [LIT.get((g, line), ("", ""))[1] for g in d.gene]
    d["score_flag"] = np.where(d.flag_score, "yes", "no"); d["ratio_flag"] = np.where(d.flag_ratio, "yes", "no")
    d = d.sort_values(["implausibility_score", "observed_over_expected"], ascending=[False, True], na_position="last")
    rna = d[d.flag_score | d.flag_ratio].copy(); rna["rank"] = range(1, len(rna) + 1)
    both = d[d.flag_score | d.flag_ratio | d.genetic_flag].copy(); both["rank"] = range(1, len(both) + 1)
    both["flagged_by"] = [" + ".join(k for k, f in (("score", s), ("ratio", r), ("genetic", gf)) if f)
                          for s, r, gf in zip(both.flag_score, both.flag_ratio, both.genetic_flag)]
    both["genetic_flag"] = np.where(both.genetic_flag, "yes", "no")
    n = dict(cell_line=line, folder=safe(line), proteins_with_RNA=int(d.implausibility_score.notna().sum()),
             proteins_modelled_by_autoencoder=int(d.observed_over_expected.notna().sum()),
             flagged_by_score=int(d.flag_score.sum()), flagged_by_ratio=int(d.flag_ratio.sum()), candidates_RNA_only=len(rna),
             genetic_biallelic_records=int((d.genetic_flag == True).sum()) if d.genetic_flag.dtype == bool else int(d.genetic_flag.astype(bool).sum()),
             candidates_RNA_and_genetic=len(both), added_by_genetic_check=len(both) - len(rna),
             documented_combinations=int((d.documented_claims > 0).sum()), documented_claims=int(d.documented_claims.sum()))
    return rna[OUTCOLS], both[OUTCOLS + ["cellosaurus_truncating_variants", "genetic_flag", "flagged_by"]], n, d


def _spread(xs, gap, lo=0.03, hi=0.97):
    """Label positions (axes fraction) at least `gap` apart, as close as possible to the marked values, in their order."""
    n = len(xs)
    if n == 0: return []
    o = np.argsort(xs); x = np.clip(np.asarray(xs, float)[o], lo, hi); y = x.copy()
    for _ in range(200):
        for j in range(1, n): y[j] = max(y[j], y[j - 1] + gap)
        if y[-1] > hi: y -= (y[-1] - hi)
        for j in range(n - 2, -1, -1): y[j] = min(y[j], y[j + 1] - gap)
        if y[0] < lo: y += (lo - y[0])
        if np.all(np.diff(y) >= gap - 1e-9) and y[0] >= lo - 1e-9 and y[-1] <= hi + 1e-9: break
    out = np.empty(n); out[o] = y; return list(out)


def hist_pair(ax0, ax1, d, line, small=False):
    """Histograms of the two scores for one line. Documented claims (black) and absences confirmed by the literature check (orange; solid =
    protein-level evidence, dashed = another published statement) are marked below a band of headroom that holds their labels."""
    sc = d.implausibility_score.dropna(); r = d.observed_over_expected.dropna()
    fs = 6 if small else 8.5
    ax0.hist(sc, bins=np.linspace(0, 1, 41), color=figstyle.BLUE, alpha=0.85); ax0.set_yscale("log"); ax0.set_xlim(-0.03, 1.03)
    b = np.linspace(-8, 4, 49); ax1.hist(np.clip(np.log2(r.clip(lower=1e-3)), -8, 4), bins=b, color=figstyle.GREEN, alpha=0.85); ax1.set_yscale("log")
    ax1.set_xlim(-8.4, 4.4); ax1.set_xticks([-8, -4, 0, 4]); ax1.set_xticklabels(["1/256", "1/16", "1", "16"])
    TOP = 0.6                                                                          # bars and marks below, labels above
    for a in (ax0, ax1):
        lo_, hi_ = a.get_ylim(); a.set_ylim(lo_, 10 ** (np.log10(lo_) + (np.log10(hi_) - np.log10(lo_)) / TOP))
    ax0.axvline(T_S, ymax=TOP, color=figstyle.RED, ls="--", lw=1.1); ax1.axvline(np.log2(T_R), ymax=TOP, color=figstyle.RED, ls="--", lw=1.1)
    marks = []
    for _, x in d[d.documented_claims > 0].iterrows(): marks.append((x, "black", "-"))
    for _, x in d[[(g, line) in LIT_PROTEIN or (g, line) in LIT_STATED for g in d.gene]].iterrows():
        marks.append((x, LITC, "-" if (x.gene, line) in LIT_PROTEIN else "--"))
    for a, key in ((ax0, "s"), (ax1, "r")):
        pts = []
        for x, col, ls in marks:
            if key == "s": val = x.implausibility_score
            else: val = np.log2(max(x.observed_over_expected, 1e-3)) if pd.notna(x.observed_over_expected) else None
            if val is None or pd.isna(val): continue
            a.axvline(val, ymax=TOP, color=col, lw=1.3, ls=ls)
            x0, x1 = a.get_xlim(); pts.append(((val - x0) / (x1 - x0), x.gene, col))
        pos = _spread([p_[0] for p_ in pts], 0.055 if not small else 0.07)
        for (fx, g, col), lx in zip(pts, pos):
            a.plot([fx, fx, lx], [TOP, TOP + 0.03, TOP + 0.06], transform=a.transAxes, color=col, lw=0.7, clip_on=False)
            a.text(lx, TOP + 0.07, g, transform=a.transAxes, rotation=90, ha="center", va="bottom", fontsize=fs, color=col)
    for a in (ax0, ax1): a.tick_params(labelsize=fs)
    return sc, r


def one_line(args):
    line, d = args
    rna, both, n, dd = tables(line, d)
    f = OUT / n["folder"]; f.mkdir(exist_ok=True)
    rna.to_csv(f / f"{n['folder']}_RNA_only.tsv", sep="\t", index=False, float_format="%.3g")
    both.to_csv(f / f"{n['folder']}_RNA_and_genetic.tsv", sep="\t", index=False, float_format="%.3g")
    plt.rcParams.update({"font.family": "DejaVu Sans"})
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.0))
    hist_pair(ax[0], ax[1], dd, line)
    ax[0].set_xlabel("Implausibility score"); ax[0].set_ylabel("Proteins"); ax[1].set_xlabel("Observed/expected RNA level"); ax[1].set_ylabel("Proteins")
    ax[0].set_title(f"{line}: implausibility score ({n['flagged_by_score']:,} of {n['proteins_with_RNA']:,} ≥ {T_S:.2f})", fontsize=9)
    ax[1].set_title(f"{line}: observed/expected ({n['flagged_by_ratio']:,} of {n['proteins_modelled_by_autoencoder']:,} < {T_R:.2f})", fontsize=9)
    fig.tight_layout(); fig.savefig(f / f"{n['folder']}_histograms.png", dpi=110); plt.close(fig)
    ws = both[both.pubmed_articles >= 1000].assign(cell_line=line, widely_used_line="yes" if line in COMMON else "no")
    return n, ws


if __name__ == "__main__":
    groups = [(l, d) for l, d in A.groupby("cell_line", observed=True, sort=False)]
    assert len(groups) == len(LINES), (len(groups), len(LINES))
    with ProcessPoolExecutor(12) as ex: RR = list(ex.map(one_line, groups, chunksize=8))
    N = [r[0] for r in RR]
    # all flagged pairs of well-studied proteins (at least 1,000 PubMed articles) in every cell line: case 1, expression and genetic checks; case 2, RNA only
    WS = pd.concat([r[1] for r in RR], ignore_index=True)
    WS = WS.sort_values(["implausibility_score", "pubmed_articles"], ascending=False, na_position="last")
    wcols = ["cell_line", "widely_used_line", "gene", "protein_name", "uniprot", "implausibility_score", "score_flag", "observed_nTPM", "expected_nTPM",
             "observed_over_expected", "ratio_flag", "cellosaurus_truncating_variants", "genetic_flag", "flagged_by", "pubmed_articles", "documented_claims",
             "literature_check", "literature_sources_verbatim"]
    c1 = WS[wcols].copy(); c1.insert(0, "rank", range(1, len(c1) + 1)); c1.to_csv(IN / "candidates_well_studied_proteins_RNA_and_genetic.tsv", sep="\t", index=False, float_format="%.3g")
    c2 = WS[(WS.score_flag == "yes") | (WS.ratio_flag == "yes")][[c for c in wcols if c not in ("cellosaurus_truncating_variants", "genetic_flag", "flagged_by")]].copy()
    c2.insert(0, "rank", range(1, len(c2) + 1)); c2.to_csv(IN / "candidates_well_studied_proteins_RNA_only.tsv", sep="\t", index=False, float_format="%.3g")
    IX = pd.DataFrame(N).sort_values("cell_line", key=lambda s: s.str.lower())
    IX.to_csv(OUT / "00_index_of_cell_lines.tsv", sep="\t", index=False)
    S = dict(n_lines=len(IX), candidates_RNA_only=int(IX.candidates_RNA_only.sum()), candidates_RNA_and_genetic=int(IX.candidates_RNA_and_genetic.sum()),
             genetic_biallelic_records=int(IX.genetic_biallelic_records.sum()), lines_with_genetic_record=int((IX.genetic_biallelic_records > 0).sum()),
             added_by_genetic_check=int(IX.added_by_genetic_check.sum()),
             median_candidates_RNA_only_per_line=float(IX.candidates_RNA_only.median()),
             genes_with_biallelic_record=int(V[V.biallelic.astype(bool)].gene.nunique()),
             score_threshold=T_S, ratio_threshold=T_R,
             well_studied_RNA_only=len(c2), well_studied_RNA_and_genetic=len(c1), well_studied_RNA_only_widely_used_lines=int((c2.widely_used_line == "yes").sum()),
             well_studied_added_by_genetic=len(c1) - len(c2), well_studied_added_by_genetic_widely_used=int(((c1.flagged_by == "genetic") & (c1.widely_used_line == "yes")).sum()))
    (IN / "summary_by_cell_line.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))

    # Figures S7.9 and S7.10: the 20 cell lines of the documented claims (S7.9) and the 7 further lines with an absence confirmed by the literature
    # check (S7.10), each line separately (A: implausibility score, B: observed/expected ratio); two figures keep the panels legible on a page
    figstyle.use(); plt.rcParams.update({"font.family": "DejaVu Sans"})
    G = dict(groups); from matplotlib.lines import Line2D
    DL = sorted(DOC.cell_line.unique(), key=str.lower)
    XL = sorted({l for _, l in LIT_PROTEIN | LIT_STATED} - set(DL), key=str.lower)
    def grid(lines, NC, path, width):
        NR = -(-len(lines) // NC)
        fig, ax = plt.subplots(2 * NR, NC, figsize=(width, 3.15 * 2 * NR + 0.9), squeeze=False)
        for k, line in enumerate(lines):
            _, _, n, dd = tables(line, G[line])
            a0, a1 = ax[k // NC, k % NC], ax[NR + k // NC, k % NC]
            hist_pair(a0, a1, dd, line, small=False)
            a0.set_title(line, fontsize=12); a1.set_title(line, fontsize=12)
            if k % NC == 0: a0.set_ylabel("Proteins", fontsize=11); a1.set_ylabel("Proteins", fontsize=11)
            if k + NC >= len(lines): a0.set_xlabel("Implausibility score", fontsize=11); a1.set_xlabel("Observed/expected RNA level", fontsize=11)
        for k in range(len(lines), NR * NC):
            for a in (ax[k // NC, k % NC], ax[NR + k // NC, k % NC]): a.axis("off")
        hl = [Line2D([], [], color=figstyle.RED, ls="--", lw=1.4), Line2D([], [], color="black", lw=1.4), Line2D([], [], color=LITC, lw=1.6),
              Line2D([], [], color=LITC, lw=1.6, ls="--")]
        hn = ["Flag threshold", "Documented published claim", "Absence confirmed at the protein level (literature check)",
              "Absence stated without a protein assay (literature check)"]
        if not any(l in set(DOC.cell_line) for l in lines): hl, hn = [hl[0]] + hl[2:], [hn[0]] + hn[2:]   # no documented claim in these lines
        for r_, lab in ((0, "A"), (NR, "B")): ax[r_, 0].text(-0.32, 1.12, lab, transform=ax[r_, 0].transAxes, fontsize=22, fontweight="bold", va="bottom")
        fig.tight_layout(h_pad=1.6, w_pad=1.2, rect=(0, 0.9 / (3.15 * 2 * NR + 0.9), 1, 1)); fig.subplots_adjust(hspace=0.55)
        fig.legend(hl, hn, loc="lower center", ncol=2, fontsize=11, frameon=False, handlelength=2.4)
        fig.savefig(path, dpi=300); plt.close(fig); print("saved", path.name)
    grid(DL, 5, IN / "Figure_S7_9_sample_check_by_cell_line.png", 17)
    grid(XL, 4, IN / "Figure_S7_10_sample_check_new_cases.png", 14)

    (OUT / "README.md").write_text(f"""# Candidate proteins for each cell line (sample check)

One folder per Human Protein Atlas cell line ({len(IX):,} lines). Each folder holds:

| File | Content |
|---|---|
| `<line>_RNA_only.tsv` | proteins flagged by the expression checks alone (implausibility score ≥ {T_S:.2f} or observed/expected RNA ratio < {T_R:.2f}) |
| `<line>_RNA_and_genetic.tsv` | the same proteins plus those with a biallelic truncating variant or deletion of the gene recorded in Cellosaurus for the line, with the recorded variants |
| `<line>_histograms.png` | histograms of the two scores over all proteins of the line, with the flag thresholds (red, dashed) and any documented claim (black) and any absence confirmed by the literature check (orange: solid, protein-level evidence; dashed, another published statement) |

`00_index_of_cell_lines.tsv` gives the counts for every line. One folder up, `candidates_well_studied_proteins_RNA_only.tsv` (case 2, expression
checks only) and `candidates_well_studied_proteins_RNA_and_genetic.tsv` (case 1, expression and genetic checks) collect the flagged pairs of all
proteins with at least 1,000 PubMed articles in every cell line, ranked by the implausibility score, with `widely_used_line` marking the 26 widely
used lines from which the 40 pairs of the literature check were taken.

Columns: `implausibility_score` (claim-plausibility model, 0–1; higher = less plausible; `score_flag` = yes at ≥ {T_S:.2f}); `observed_nTPM` (Human Protein
Atlas RNA level in the line); `expected_nTPM` (level predicted by the denoising autoencoder from the rest of the line's transcriptome; only for the
12,000 most variable genes); `observed_over_expected` (lower = less plausible; `ratio_flag` = yes below {T_R:.2f}); `documented_claims` (published
erroneous claims of this protein in this line, S. David preprint); `pubmed_articles` (articles linked to the gene in NCBI gene2pubmed, a guide to
how often the protein is studied); `literature_check` and `literature_sources_verbatim` (for the 40 pairs checked against the literature:
the classification and each source with its PubMed/PMC identifier and the verbatim statement; `literature_check_top40.md` gives the full record); `cellosaurus_truncating_variants` (stop-gain, frameshift, canonical splice-site
variants or deletion of the gene recorded in Cellosaurus); `genetic_flag` (yes when biallelic: homozygous, hemizygous, or two different truncating
variants); `flagged_by` (which checks flag the pair). Rows are sorted by the implausibility score.

A flag marks a claim of this protein in this line for which evidence of expression is worth requesting (for example a positive control or a
knockout lane); it is not proof that the protein is absent. Reference RNA data describe untreated cells, so treatment, overexpression or
knockdown reported in a study must be taken into account. Produced by `code/73b_candidates_by_cell_line.py`.
""")
