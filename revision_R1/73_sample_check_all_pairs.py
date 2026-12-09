"""Step 73: the sample check for every protein-cell line pair, and loss-of-function variants recorded in Cellosaurus.

The Explorer's Sample check (and wb_check_claim.py) gives two expression scores for a claim "protein X in cell line L":
  - the implausibility score (logistic model of step 19; 0-1, HIGHER = less plausible; flag at >= the stored threshold), and
  - the observed/expected ratio (denoising autoencoder of step 36; observed nTPM relative to the level the rest of the line's transcriptome
    predicts; LOWER = less plausible; flag below the stored threshold).
This step recomputes both for all pairs from the Explorer's own data files (docs/explorer/data/celllines), so the numbers are exactly those the
Explorer shows, and tabulates how many pairs fall above successive thresholds.

Expression cannot reveal a protein lost through a mutation that leaves the transcript in place (for example the BAX frameshifts of Jurkat cells:
BAX mRNA is still measured, at 0.68 times the expected level, but no full-length protein is made). Cellosaurus records such sequence variations with their
zygosity and literature source. A variant is classed as truncating (stop-gain 'Ter' or '*', frameshift 'fs', canonical splice-site change, or deletion of
the gene; promoter and in-frame splice variants are not) and as biallelic when it is homozygous or hemizygous, when the gene is deleted homozygously, or when two different truncating variants are
recorded for the same gene in the line. The Explorer and wb_check_claim.py show any truncating variant and add a flag for biallelic ones. These
records come from the same literature as the documented claims, so their agreement with those claims is not an independent test.

Inputs: docs/explorer/data/celllines (meta.json, L*.bin, X*.bin), docs/explorer/data/human_apparent.json, inputs/cellosaurus/cellosaurus.txt,
results/46_cell_line_contamination/hpa_cell_lines_cellosaurus.tsv, inputs/impossible_proteins/supplementary_file_1.xlsx,
results/32_claim_scenarios/scenarios.tsv, inputs/ncbi_gene (publication counts).
Outputs: results/73_sample_check_pairs/ and docs/explorer/data/celllines/lof.json.
"""
import sys, json, re, base64, gzip; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
try:
    import figstyle                                   # house figure style (not distributed with the repository)
except ImportError:                                   # plain matplotlib defaults
    class figstyle:
        BLUE, GREEN, RED = "#1f77b4", "#2ca02c", "#d62728"
        use = staticmethod(lambda: None)
        @staticmethod
        def letters(fig, grid):
            for k, ax in enumerate(grid[0]): ax.text(-0.12, 1.06, "ABC"[k], transform=ax.transAxes, fontsize=20, fontweight="bold")

out = RES / "73_sample_check_pairs"; out.mkdir(parents=True, exist_ok=True)
DD = GH / "docs/explorer/data"; CL = DD / "celllines"
meta = json.loads((CL / "meta.json").read_text()); LINES = meta["lines"]; NL = len(LINES)
H = json.loads((DD / "human_apparent.json").read_text()); P = H["p"]
GENE = np.array([g or a for g, a in zip(P["gene"], P["acc"])]); ACC = np.array(P["acc"]); NP = len(GENE)
u8 = lambda s: np.frombuffer(base64.b64decode(s), dtype=np.uint8); f32 = lambda s: np.frombuffer(base64.b64decode(s), dtype=np.float32)
present = u8(meta["hpa_present"]).astype(bool); med = f32(meta["median_log2"]).astype(float); mad = f32(meta["mad_log2"]).astype(float)
loss = f32(meta["loss_freq"]).astype(float); Q = u8(meta["quantiles_u8"]).reshape(-1, 101).astype(float) / 16
M = meta["model"]; NN = meta["nn_expected"]; T_S = M["flag_threshold"]; T_R = NN["threshold_residual_log2"]
assert len(present) == NP

# ---- observed / expected matrices (proteins x lines), as stored for the Explorer
Lm = np.stack([np.frombuffer((CL / f"L{k}.bin").read_bytes(), dtype=np.uint8) for k in range(NL)], axis=1)
Xm = np.stack([np.frombuffer((CL / f"X{k}.bin").read_bytes(), dtype=np.uint8) for k in range(NL)], axis=1)
V = Lm / 16.0
PQ = np.linspace(0, 1, 101)
pct = np.zeros_like(V)
for i in np.where(present)[0]:                       # within-gene percentile from the stored quantiles (pctFromQuant in app.js)
    q = Q[i]; v = V[i]; j = np.searchsorted(q, v, side="left"); jj = np.clip(j, 1, 100)
    dq = q[jj] - q[jj - 1]
    with np.errstate(invalid="ignore", divide="ignore"):
        p = np.where(dq == 0, PQ[jj - 1], PQ[jj - 1] + (PQ[jj] - PQ[jj - 1]) * (v - q[jj - 1]) / np.where(dq == 0, 1, dq))
    p = np.where(v <= q[0], 0.0, np.where(v > q[-1], 1.0, p)); pct[i] = p
F = [V, pct, (V - med[:, None]) / mad[:, None], np.repeat(loss[:, None], NL, axis=1)]
z = M["intercept"] + sum(c * (f - m) / s for c, f, m, s in zip(M["coef"], F, M["mean"], M["scale"]))
S = 1 / (1 + np.exp(-np.clip(z, -60, 60)))
modelled = Xm != 255
R = np.where(modelled, (Lm.astype(float) - Xm) / 16.0, np.nan)          # log2 observed/expected
obs = 2 ** V - 1; exp_ = np.where(modelled, 2 ** (Xm / 16.0) - 1, np.nan)
flagS = present[:, None] & (S >= T_S); flagN = modelled & (R < T_R)

# ---- Cellosaurus truncating variants for the Human Protein Atlas lines
hl = pd.read_csv(RES / "46_cell_line_contamination/hpa_cell_lines_cellosaurus.tsv", sep="\t")
ac2line = {}
for r in hl.itertuples():
    if isinstance(r.accession, str) and r.cell_line in LINES: ac2line.setdefault(r.accession, []).append(LINES.index(r.cell_line))
recs = (REV / "inputs/cellosaurus/cellosaurus.txt").read_text(encoding="utf-8").split("\n//\n")
# truncating = stop-gain (Ter or *, three- or one-letter code; not a stop loss such as p.Ter1069Trpins... or an extension 'ext'), frameshift (fs) or canonical splice-site change
# (c.N+1/+2 or -1/-2) in the HGVS field, or a note 'Splice donor/acceptor/site mutation' that is not in-frame. Case-sensitive and applied to the
# variant fields only: an earlier case-insensitive search of the whole line also matched 'promoter' (TERT promoter C228T/C250T) and gene names
# containing 'fs' (WFS1, NDUFS1), and missed one-letter stop codes such as p.R222*.
_STOP = re.compile(r"(?<!p\.)(?<!p\.\()(?:Ter|\*)")      # a stop codon as the new residue (p.Ter... is a stop loss)
_FS = re.compile(r"fs"); _SPL = re.compile(r"c\.\d+[+-][12][ACGT]>")
_SPLN = re.compile(r"Note=(?:[^;(]*\. )?Splice (?:donor|acceptor|site) mutation(?![^;(]*in-frame)")
def is_truncating(sv, desc):
    if "ext" in desc: return False                                   # stop-loss extension
    return bool(_STOP.search(desc) or _FS.search(desc) or _SPL.search(desc) or _SPLN.search(sv))
rows = []
for rec in recs:
    m = re.search(r"^AC   (CVCL_\w+)", rec, re.M)
    if not m or m.group(1) not in ac2line: continue
    for sv in re.findall(r"^CC   Sequence variation: (.+)$", rec, re.M):
        parts = [p.strip() for p in sv.split(";")]
        if parts[0] not in ("Mutation", "Gene deletion") or len(parts) < 4: continue
        gene = parts[3]; zyg = (re.search(r"Zygosity=(\w+)", sv) or [None, ""])[1]
        desc = parts[5] if parts[0] == "Mutation" and len(parts) > 5 else "gene deletion"
        trunc = parts[0] == "Gene deletion" or (parts[0] == "Mutation" and is_truncating(sv, desc))
        if not trunc: continue
        pmid = ";".join(re.findall(r"PubMed=(\d+)", sv))
        for k in ac2line[m.group(1)]:
            rows.append(dict(line=LINES[k], line_index=k, cellosaurus=m.group(1), gene=gene, kind=parts[0], variant=desc, zygosity=zyg, pubmed=pmid))
LOF = pd.DataFrame(rows).drop_duplicates()
g2i = {}
for i, g in enumerate(GENE): g2i.setdefault(str(g).upper(), []).append(i)
def biallelic(d):
    if d.zygosity.isin(["Homozygous", "Hemizygous"]).any(): return True
    return d[d.kind == "Mutation"].variant.nunique() >= 2
G = LOF.groupby(["line_index", "gene"])
LOFS = pd.DataFrame([dict(line_index=k, line=LINES[k], gene=g, biallelic=biallelic(d), n_variants=len(d),
                          variants="; ".join(f"{v} ({z or 'zygosity not recorded'})" for v, z in zip(d.variant, d.zygosity)),
                          pubmed=";".join(sorted(set(";".join(d.pubmed).split(";")) - {""}))) for (k, g), d in G])
LOFS.to_csv(out / "cellosaurus_truncating_variants_hpa_lines.tsv", sep="\t", index=False)
flagG = np.zeros((NP, NL), bool); noteG = np.zeros((NP, NL), bool)
lofjs = {}
for r in LOFS.itertuples():
    for i in g2i.get(r.gene.upper(), []):
        noteG[i, r.line_index] = True; flagG[i, r.line_index] |= bool(r.biallelic)
        lofjs.setdefault(str(r.line_index), {})[str(i)] = [int(r.biallelic), r.variants + (f" (PubMed {r.pubmed.replace(';', ', ')})" if r.pubmed else "")]
(CL / "lof.json").write_text(json.dumps(dict(source="Cellosaurus (Bairoch 2018), release downloaded 30 Nov 2026: 'Sequence variation' records of stop-gain, frameshift and canonical splice-site mutations and gene deletions; biallelic = homozygous, hemizygous, or two different truncating variants of the gene in the line",
                                         lines=lofjs), separators=(",", ":")))

# ---- documented claims (S. David) and the random literature-weighted pairs of step 32
PM = {"VHL": "VHL", "STK11": "STK11", "STAT3": "STAT3", "PTEN": "PTEN", "ATG5": "ATG5", "BAX": "BAX", "caspase-3": "CASP3", "p16-INK4a": "CDKN2A", "p53": "TP53", "E-cadherin": "CDH1"}
cl = pd.read_excel(REV / "inputs/impossible_proteins/supplementary_file_1.xlsx", sheet_name="List of Erroneous Claims")
cl["gene"] = cl.protein.map(PM); cl["line"] = cl.cell_line.replace({"Jurkat": "JURKAT"})
ncl = cl.groupby(["gene", "line"]).size()
def gi(g):                                            # first entry of the gene with RNA data (as the Explorer search returns the canonical entry first)
    c = [i for i in g2i.get(g.upper(), []) if present[i]]; return c[0] if c else None
def row(i, k, **kw):
    return dict(gene=GENE[i], accession=ACC[i], cell_line=LINES[k], observed_nTPM=round(float(obs[i, k]), 1),
                expected_nTPM=(round(float(exp_[i, k]), 1) if modelled[i, k] else None), observed_over_expected=(round(float(2 ** R[i, k]), 2) if modelled[i, k] else None),
                implausibility_score=round(float(S[i, k]), 3), flag_score=bool(flagS[i, k]), flag_ratio=bool(flagN[i, k]),
                expression_flag=bool(flagS[i, k] or flagN[i, k]), cellosaurus_truncating=bool(noteG[i, k]), cellosaurus_biallelic=bool(flagG[i, k]),
                deployed_check=bool(flagS[i, k] or flagN[i, k] or flagG[i, k]), **kw)
ev = []
for g in sorted(set(PM.values())):
    i = gi(g)
    for k in range(NL): ev.append(row(i, k, documented_claims=int(ncl.get((g, LINES[k]), 0))))
EV = pd.DataFrame(ev); EV.to_csv(out / "evaluation_set_10_proteins_all_lines.tsv", sep="\t", index=False)
DOC = EV[EV.documented_claims > 0].copy()
var = {"JURKAT": "Jurkat"}
DOC["cellosaurus_variants"] = [("; ".join(LOFS[(LOFS.line == r.cell_line) & (LOFS.gene == r.gene)].variants) or "none recorded") for r in DOC.itertuples()]
DOC.to_csv(out / "documented_combinations.tsv", sep="\t", index=False)
UNS = EV[EV.documented_claims == 0]
sc = pd.read_csv(RES / "32_claim_scenarios/scenarios.tsv", sep="\t"); sc = sc[sc.family.str.startswith("D")]
low = {l.lower().replace("-", "").replace(" ", ""): k for k, l in enumerate(LINES)}
RW = pd.DataFrame([row(gi(r.gene), low[r.line.lower().replace("-", "").replace(" ", "")]) for r in sc.itertuples() if gi(r.gene) is not None])
RW.to_csv(out / "random_literature_weighted_pairs_400.tsv", sep="\t", index=False)
allp = present[:, None] & np.ones((1, NL), bool)
summ = dict(
    n_pairs_with_rna=int(allp.sum()), n_pairs_modelled_by_autoencoder=int(modelled.sum()),
    pct_all_pairs_flag_score=100 * float(flagS[allp].mean()), pct_all_pairs_flag_ratio=100 * float(flagN[allp].mean()),
    pct_all_pairs_expression_flag=100 * float((flagS | flagN)[allp].mean()), pct_all_pairs_cellosaurus_biallelic=100 * float(flagG[allp].mean()),
    pct_all_pairs_deployed=100 * float((flagS | flagN | flagG)[allp].mean()),
    documented=dict(n=len(DOC), claims=int(DOC.documented_claims.sum()), expression=int(DOC.expression_flag.sum()), expression_claims=int(DOC[DOC.expression_flag].documented_claims.sum()),
                    cellosaurus_biallelic=int(DOC.cellosaurus_biallelic.sum()), cellosaurus_any=int(DOC.cellosaurus_truncating.sum()),
                    deployed=int(DOC.deployed_check.sum()), deployed_claims=int(DOC[DOC.deployed_check].documented_claims.sum()),
                    missed_by_expression=DOC[~DOC.expression_flag][["gene", "cell_line", "documented_claims", "observed_nTPM", "cellosaurus_variants"]].to_dict("records")),
    same_10_proteins_other_lines=dict(n=len(UNS), expression=100 * float(UNS.expression_flag.mean()), cellosaurus_biallelic=100 * float(UNS.cellosaurus_biallelic.mean()),
                                      deployed=100 * float(UNS.deployed_check.mean()),
                                      biallelic_among_expression_flagged=100 * float(UNS[UNS.expression_flag].cellosaurus_biallelic.mean()),
                                      biallelic_among_not_flagged=100 * float(UNS[~UNS.expression_flag].cellosaurus_biallelic.mean())),
    random_400=dict(n=len(RW), expression=int(RW.expression_flag.sum()), cellosaurus_biallelic=int(RW.cellosaurus_biallelic.sum()), deployed=int(RW.deployed_check.sum())))
# enrichment of recorded genetic loss among flagged pairs, all proteins (an external check of the expression flags)
fl = (flagS | flagN)[allp]; gl = flagG[allp]
summ["all_pairs_biallelic_given_expression_flag_pct"] = 100 * float(gl[fl].mean()); summ["all_pairs_biallelic_given_no_flag_pct"] = 100 * float(gl[~fl].mean())

# ---- threshold table (histogram of the scores)
TH = []
for t in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, round(T_S, 2), 0.8, 0.9, 0.95, 0.99]:
    a = (S >= t)[allp]; TH.append(dict(score="implausibility score", threshold=f">= {t}", pairs=int(a.sum()), pct_pairs=round(100 * float(a.mean()), 2),
                                       documented_combinations=int((DOC.implausibility_score >= t).sum()), documented_claims=int(DOC[DOC.implausibility_score >= t].documented_claims.sum())))
for t in [1.0, 0.75, 0.5, round(2 ** T_R, 2), 0.25, 0.125, 0.0625]:
    a = (2 ** R < t)[modelled]; d = DOC.observed_over_expected.fillna(9) < t
    TH.append(dict(score="observed/expected ratio", threshold=f"< {t}", pairs=int(a.sum()), pct_pairs=round(100 * float(a.mean()), 2),
                   documented_combinations=int(d.sum()), documented_claims=int(DOC[d].documented_claims.sum())))
pd.DataFrame(TH).to_csv(out / "threshold_counts.tsv", sep="\t", index=False)

# ---- all pairs (every protein with RNA data x every line), split into files below 95 MB for the repository
order = np.argsort(GENE, kind="stable"); part, rowsz, fh = 0, 0, None
def opener(p): return gzip.open(out / f"all_pairs_part{p}.tsv.gz", "wt", compresslevel=9)
hdr = "gene\taccession\tcell_line\tobserved_nTPM\texpected_nTPM\tobserved_over_expected\timplausibility_score\tflag_score\tflag_ratio\tcellosaurus_biallelic_truncating\n"
for old in out.glob("all_pairs_part*.tsv.gz"): old.unlink()
fh = opener(1); fh.write(hdr); part = 1; nrow = 0
for i in order:
    if not present[i]: continue
    for k in range(NL):
        fh.write(f"{GENE[i]}\t{ACC[i]}\t{LINES[k]}\t{obs[i, k]:.1f}\t" + (f"{exp_[i, k]:.1f}\t{2 ** R[i, k]:.2f}" if modelled[i, k] else "\t") +
                 f"\t{S[i, k]:.3f}\t{int(flagS[i, k])}\t{int(flagN[i, k])}\t{int(flagG[i, k])}\n")
    nrow += NL
    if nrow >= 6_000_000:
        fh.close(); part += 1; fh = opener(part); fh.write(hdr); nrow = 0
fh.close()
summ["all_pairs_files"] = {p.name: p.stat().st_size for p in sorted(out.glob("all_pairs_part*.tsv.gz"))}

# ---- pairs for a literature check: most-studied proteins in widely used lines, ranked by the implausibility score
with gzip.open(REV / "inputs/ncbi_gene/gene2pubmed.gz", "rt") as f:
    g2p = pd.read_csv(f, sep="\t", usecols=[0, 1], names=["tax", "gid"], header=0)
g2p = g2p[g2p.tax == 9606].gid.value_counts()
with gzip.open(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", "rt") as f:
    gi_ = pd.read_csv(f, sep="\t", usecols=[1, 2]); gi_.columns = ["gid", "sym"]
npub = gi_.assign(n=gi_.gid.map(g2p).fillna(0)).groupby("sym").n.max()
COMMON = ["HeLa", "HEK293", "MCF-7", "A-549", "Hep-G2", "JURKAT", "PC-3", "LNCaP", "HCT 116", "SH-SY5Y", "U2OS", "K-562", "THP-1", "MDA-MB-231",
          "HL-60", "U-87MG ATCC", "CACO-2", "HT-29", "A-431", "SK-BR-3", "DU145", "U-937", "Calu-3", "MOLT-4", "RPMI-8226", "HUVEC/TERT2"]
ck = [LINES.index(l) for l in COMMON if l in LINES]
cand = []
for i in np.where(present)[0]:
    n = float(npub.get(str(GENE[i]), 0))
    if n < 1000: continue
    for k in ck:
        if flagS[i, k] or flagN[i, k]: cand.append(row(i, k, publications=int(n)))
CA = pd.DataFrame(cand).sort_values(["implausibility_score", "publications"], ascending=False)
CA["documented_by_David"] = [ncl.get((g, l), 0) > 0 for g, l in zip(CA.gene, CA.cell_line)]
CA.to_csv(out / "flagged_pairs_common_lines_well_studied.tsv", sep="\t", index=False)
nd = CA[~CA.documented_by_David]; pick = nd.drop_duplicates("gene").head(40)          # highest-scoring pair of each protein, for the literature check
pick = pick[["gene", "cell_line", "observed_nTPM", "expected_nTPM", "observed_over_expected", "implausibility_score", "flag_score", "flag_ratio", "publications"]]
pick.insert(0, "rank", range(1, len(pick) + 1)); pick.to_csv(out / "literature_check_pairs_top40.tsv", sep="\t", index=False)
summ["flagged_pairs_common_lines_well_studied"] = len(CA); summ["common_lines_found"] = [LINES[k] for k in ck]
(out / "summary.json").write_text(json.dumps(summ, indent=1, default=str)); print(json.dumps(summ, indent=1, default=str)[:3000])

# ---- figure: distributions over all pairs, thresholds and the documented combinations
figstyle.use(); fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.9), gridspec_kw=dict(width_ratios=[1, 1, 0.85]))
bins = np.linspace(0, 1, 51); ax[0].hist(S[allp], bins=bins, color=figstyle.BLUE, alpha=0.85)
ax[0].set_yscale("log"); ax[0].axvline(T_S, color=figstyle.RED, ls="--", lw=1.4, label=f"Flag threshold ({T_S:.2f})")
for v in DOC.implausibility_score: ax[0].axvline(v, ymin=0, ymax=0.06, color="black", lw=1)
ax[0].set_xlabel("Implausibility score"); ax[0].set_ylabel("Protein-cell line pairs"); ax[0].set_title("Implausibility score"); ax[0].legend(loc="upper left")
lr = R[modelled]; b2 = np.linspace(-8, 4, 61); ax[1].hist(np.clip(lr, -8, 4), bins=b2, color=figstyle.GREEN, alpha=0.85); ax[1].set_yscale("log")
ax[1].axvline(T_R, color=figstyle.RED, ls="--", lw=1.4, label=f"Flag threshold ({2 ** T_R:.2f})")
for v in DOC.observed_over_expected.dropna(): ax[1].axvline(np.log2(v), ymin=0, ymax=0.06, color="black", lw=1)
ax[1].set_xticks(range(-8, 5, 2)); ax[1].set_xticklabels(["1/256", "1/64", "1/16", "1/4", "1", "4", "16"])
ax[1].set_xlabel("Observed/expected RNA level"); ax[1].set_ylabel("Protein-cell line pairs"); ax[1].set_title("Observed/expected RNA level"); ax[1].legend(loc="upper left")
tt = np.linspace(0, 1, 101); sa = S[allp]
ax[2].plot(tt, [100 * float((sa >= t).mean()) for t in tt], color=figstyle.BLUE, lw=2, label="All pairs")
ax[2].plot(tt, [100 * float((DOC.implausibility_score >= t).mean()) for t in tt], color="black", lw=2, label="Documented combinations")
ax[2].axvline(T_S, color=figstyle.RED, ls="--", lw=1.4); ax[2].set_xlabel("Implausibility score threshold"); ax[2].set_ylabel("Pairs at or above threshold (%)")
ax[2].set_title("Pairs above each threshold"); ax[2].set_ylim(0, 102); ax[2].legend(loc="lower left")
fig.tight_layout(); fig.subplots_adjust(left=0.07, wspace=0.3); figstyle.letters(fig, [[ax[0], ax[1], ax[2]]])
fig.savefig(out / "Figure_S7_9_sample_check_distributions.png", dpi=300); print("saved", out)
