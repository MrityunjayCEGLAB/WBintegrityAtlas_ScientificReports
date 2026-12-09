"""Step 36c: uncertainty of the share of the 230 documented claims flagged by the two fixed rules that need no threshold fitting, the high-priority
neighbourhood (theoretical masses) and RNA below 1 nTPM in the claimed line, by bootstrap over proteins (the ten proteins resampled with replacement,
all their cell lines kept, claims weighted by their number; 2,000 replicates, as in step 36b). The autoencoder interval is taken from step 36b, where
its threshold is re-set in every replicate. Comparator shares (all human proteins for the mass flag; the same proteins in the other cell lines for
the RNA rules) are copied from step 18 so that the figure reads one table.
Input: results/18_editorial_simulation/A_per_protein_cell_line.tsv, A_impossible_proteins_checks.tsv; results/36_neural_expected_expression/bootstrap_by_protein.tsv
Output: results/36_neural_expected_expression/bootstrap_documented_shares.tsv
"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import RES

A = pd.read_csv(RES / "18_editorial_simulation/A_per_protein_cell_line.tsv", sep="\t")
K = pd.read_csv(RES / "18_editorial_simulation/A_impossible_proteins_checks.tsv", sep="\t").set_index("check")
BT = pd.read_csv(RES / "36_neural_expected_expression/bootstrap_by_protein.tsv", sep="\t").set_index("score")
w = A.n_claims.to_numpy(float)
rules = {"high-priority neighbourhood": A.mw_flag_high.to_numpy(bool), "RNA < 1 nTPM": (A.nTPM < 1).to_numpy()}
genes = A.protein.unique(); gidx = {g: np.where(A.protein == g)[0] for g in genes}; rng = np.random.default_rng(3602)
B = {k: [] for k in rules}
for _ in range(2000):
    idx = np.concatenate([gidx[g] for g in rng.choice(genes, len(genes), replace=True)])
    for k, f in rules.items(): B[k].append(np.average(f[idx], weights=w[idx]))
comp = {"high-priority neighbourhood": ("all human proteins", K.loc["A1 MW flag (high-priority neighbourhood)", "flag_rate_unselected_claims"]),
        "RNA < 1 nTPM": ("same proteins, other cell lines", K.loc["A2 expression nTPM < 1", "flag_rate_unselected_claims"])}
rows = [dict(rule=k, documented_share=float(np.average(f, weights=w)), ci95_lo=float(np.percentile(B[k], 2.5)), ci95_hi=float(np.percentile(B[k], 97.5)),
             comparator=comp[k][0], comparator_share=float(comp[k][1]), threshold_set_on_comparator=False) for k, f in rules.items()]
nn = BT.loc["neural residual (label-free)"]
rows.append(dict(rule="denoising autoencoder", documented_share=float(nn.claim_weighted_sensitivity_at_10pct), ci95_lo=float(nn.ci95_lo), ci95_hi=float(nn.ci95_hi),
                 comparator="same proteins, other cell lines", comparator_share=0.10, threshold_set_on_comparator=True))
# the decision table of the Explorer (Eq. 24 without the genetic check): implausibility score >= 0.72 (model refitted on all combinations) or
# observed/expected RNA < 0.46 (autoencoder residual below its 10th percentile among comparison claims); share of comparison claims it queries
import json
Mj = json.loads((RES / "19_claim_plausibility/claim_plausibility_model.json").read_text())
D = pd.read_csv(RES / "36_neural_expected_expression/claim_level_scores.tsv", sep="\t")
Xs = (D[Mj["features"]].to_numpy() - np.array(Mj["mean"])) / np.array(Mj["scale"])
fs = 1 / (1 + np.exp(-(Xs @ np.array(Mj["coef"]) + Mj["intercept"]))) >= Mj["flag_threshold"]
fn = D.nn_residual.to_numpy() < np.quantile(D.nn_residual[D.y == 0], 0.10)
y1 = (D.y == 1).to_numpy(); wd = np.where(D.n_claims > 0, D.n_claims, 1)
rows.append(dict(rule="decision table (score or ratio)", documented_share=float(np.average((fs | fn)[y1], weights=wd[y1])), ci95_lo=np.nan, ci95_hi=np.nan,
                 comparator="same proteins, other cell lines", comparator_share=float((fs | fn)[~y1].mean()), threshold_set_on_comparator=True,
                 note=f"documented combinations flagged {int((fs | fn)[y1].sum())} of {int(y1.sum())}; comparison claims flagged by both checks "
                      f"{100 * float((fs & fn)[~y1].mean()):.1f}%; score fitted on the documented claims, so its documented share is in-sample"))
out = pd.DataFrame(rows); out.to_csv(RES / "36_neural_expected_expression/bootstrap_documented_shares.tsv", sep="\t", index=False)
print(out.round(3).to_string(index=False))
