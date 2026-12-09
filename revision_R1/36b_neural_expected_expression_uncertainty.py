"""Step 36b: uncertainty and workload of the label-free neural expected-expression check (step 36).
(i) Bootstrap over proteins (the 10 proteins are resampled with replacement, all their lines kept; 2,000 replicates) of the claim-weighted sensitivity at a
    10% reference flag rate, for the neural residual, the RNA level and the trained logistic model (leave-one-protein-out), and of the paired differences.
(ii) A fixed, deployable threshold on the residual (log2 units), defined as the residual that flags 10% of the reference claims, and the share of all modelled
    gene x cell-line pairs it flags (unweighted and weighted by publications, i.e. the literature population of step 29).
(iii) Per documented combination: whether each check flags it (which impossible claims the neural check catches and misses, and why).
Outputs: results/36_neural_expected_expression/
"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
out = RES / "36_neural_expected_expression"
D = pd.read_csv(out / "claim_level_scores.tsv", sep="\t")
lopo_pred = pd.read_csv(RES / "19_claim_plausibility/claim_level_predictions_LOPO.tsv", sep="\t")   # step-19 held-out predictions (logistic, combined features), read for reference only
y = D.y.to_numpy(); w = np.where(D.n_claims > 0, D.n_claims, 1)
S = {"neural residual (label-free)": -D.nn_residual.to_numpy(), "RNA level (label-free)": -D.log2_nTPM.to_numpy(),
     "trained logistic (expression; held-out protein)": D["p_logistic_expression_only"].to_numpy(), "trained neural network (expression; held-out protein)": D["p_neural_network_expression_only"].to_numpy()}
def sens(s, idx):
    yy, ss, ww = y[idx], s[idx], w[idx]; thr = np.quantile(ss[yy == 0], 0.90); return float(np.average(ss[yy == 1] >= thr, weights=ww[yy == 1]))
genes = D.gene.unique(); gidx = {g: np.where(D.gene == g)[0] for g in genes}; rng = np.random.default_rng(3602)
B = {k: [] for k in S}
for b in range(2000):
    gs = rng.choice(genes, len(genes), replace=True); idx = np.concatenate([gidx[g] for g in gs])
    if y[idx].sum() == 0: continue
    for k, s in S.items(): B[k].append(sens(s, idx))
allidx = np.arange(len(D)); rows = []
for k, s in S.items():
    v = np.array(B[k]); rows.append(dict(score=k, claim_weighted_sensitivity_at_10pct=sens(s, allidx), ci95_lo=float(np.percentile(v, 2.5)), ci95_hi=float(np.percentile(v, 97.5))))
base = "neural residual (label-free)"
for k in S:
    if k == base: continue
    d = np.array(B[base]) - np.array(B[k])
    rows.append(dict(score=f"difference: neural residual minus {k}", claim_weighted_sensitivity_at_10pct=sens(S[base], allidx) - sens(S[k], allidx),
                     ci95_lo=float(np.percentile(d, 2.5)), ci95_hi=float(np.percentile(d, 97.5)), pct_bootstrap_gt0=100 * float(np.mean(d > 0))))
BT = pd.DataFrame(rows); BT.to_csv(out / "bootstrap_by_protein.tsv", sep="\t", index=False)
# (ii) fixed threshold and proteome-wide workload
thr_res = float(np.quantile(D.nn_residual[y == 0], 0.10))
Z = np.load(out / "cache/expected_log2ntpm_cv.npz", allow_pickle=False); E, lines, gk = Z["E"], Z["lines"], Z["genes"]
X = np.load(out / "cache/hpa_celline_log2ntpm.npz", allow_pickle=False); gi = {g: i for i, g in enumerate(X["genes"])}
assert (X["lines"] == lines).all()
Xo = X["X"][:, [gi[g] for g in gk]]; R = Xo - E
flag = R < thr_res
pubs = pd.read_csv(RES / "16_source_ranking/gene_features_human.tsv", sep="\t").assign(g=lambda x: x.gene.astype(str).str.upper()).drop_duplicates("g").set_index("g").log_publications
pw = np.expm1(pubs.reindex(pd.Index(gk).str.upper()).fillna(0.0)).to_numpy()
per_gene = flag.mean(0)
# all modelled pairs are counted; the literature population is not restricted to genes with RNA >= 1 nTPM in other lines
W = dict(threshold_residual_log2=thr_res, threshold_fold=float(2 ** thr_res), pct_all_modelled_pairs_flagged=100 * float(flag.mean()),
         pct_pairs_flagged_publication_weighted=100 * float(np.average(per_gene, weights=pw)) if pw.sum() > 0 else None,
         pct_flagged_among_pairs_with_rna_ge1=100 * float(flag[Xo >= 1].mean()), pct_flagged_among_pairs_with_rna_lt1=100 * float(flag[Xo < 1].mean()),
         n_modelled_genes=int(len(gk)), n_lines=int(len(lines)))
# (iii) per documented combination
P = D[D.y == 1].copy()
for k, s in S.items():
    thr = np.quantile(s[y == 0], 0.90); P[f"flag: {k}"] = s[y == 1] >= thr
P[["gene", "line", "n_claims", "nTPM", "nn_expected_log2", "nn_residual"] + [c for c in P if c.startswith("flag: ")]].sort_values(["gene", "line"]).to_csv(out / "documented_combinations_flags.tsv", sep="\t", index=False)
W["documented_caught_by_neural_not_rna"] = P[P["flag: neural residual (label-free)"] & ~P["flag: RNA level (label-free)"]][["gene", "line", "n_claims"]].to_dict("records")
W["documented_caught_by_rna_not_neural"] = P[~P["flag: neural residual (label-free)"] & P["flag: RNA level (label-free)"]][["gene", "line", "n_claims"]].to_dict("records")
W["documented_missed_by_both"] = P[~P["flag: neural residual (label-free)"] & ~P["flag: RNA level (label-free)"]][["gene", "line", "n_claims"]].to_dict("records")
(out / "uncertainty_and_workload.json").write_text(json.dumps(dict(bootstrap=BT.to_dict("records"), workload=W), indent=1, default=float))
pd.set_option("display.width", 250); print(BT.round(3).to_string()); print(json.dumps(W, indent=1, default=float))
