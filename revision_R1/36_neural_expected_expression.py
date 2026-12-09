"""Step 36: label-free neural 'expected expression' model for the sample check; the documented claims are not used in training.

The trained claim model (step 19) learns from the 25 documented impossible (protein, cell line) combinations, so its sensitivity on those
claims is optimistic for new proteins (in-sample; step 32). Here a neural network is asked to flag the same claims without being trained on them.
A cell line's transcriptome predicts how much of each gene it should express (lineage programmes, co-regulated genes). A gene that is deleted or
silenced in one line is far below what the rest of that line's transcriptome predicts. A denoising autoencoder learns these dependencies from all
Human Protein Atlas cell lines and all genes; no claim, mutation or label is used in training.
Model: input = log2(nTPM+1) of the 12,000 most variable genes (+ any gene that is scored) in one cell line, standardised per gene; a random 25% of genes are
hidden in training (set to 0) and must be reconstructed from the rest; encoder n -> 512 -> 64, decoder 64 -> 512 -> n (n = 12,000 + scored genes); ReLU,
dropout 0.1, Adam, mean squared error on the hidden genes, 60 epochs, 5 seeds averaged. Cross-validation: 5 folds of cell lines; a line's expected value
of gene g is predicted by a network not trained on that line, with gene g (and its block of 1/10 of the genes) hidden.
Score of a claim (X, L): residual = observed - expected log2 level of X in L, and residual z = residual / SD of X's residuals over all lines.
Evaluated on the 25 documented combinations (230 claims) against the same 10 proteins in all other lines (step 19 table), label-free (no fitting to labels),
and as an extra feature of the claim models (logistic, boosting, neural network; leave-one-protein-out).
Run with: tools/venv_nn/bin/python code/36_neural_expected_expression.py
Outputs: results/36_neural_expected_expression/
"""
import sys, json, zipfile, time, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, pandas as pd, torch
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); from common import REV, RES
out = RES / "36_neural_expected_expression"; out.mkdir(parents=True, exist_ok=True); cache = out / "cache"; cache.mkdir(exist_ok=True)
torch.set_num_threads(14)
PM = {"VHL": "VHL", "STK11": "STK11", "STAT3": "STAT3", "PTEN": "PTEN", "ATG5": "ATG5", "BAX": "BAX", "caspase-3": "CASP3", "p16-INK4a": "CDKN2A", "p53": "TP53", "E-cadherin": "CDH1"}
TARGET = list(PM.values())
# expression matrix (lines x genes), cached
cf = cache / "hpa_celline_log2ntpm.npz"
if not cf.exists():
    with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z:
        R = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
    R["Gene name"] = R["Gene name"].astype(str)
    Mx = R.pivot_table(index="Cell line", columns="Gene name", values="nTPM", aggfunc="max")
    np.savez_compressed(cf, X=np.log2(Mx.to_numpy(np.float32) + 1), lines=np.array(Mx.index, dtype=str), genes=np.array(Mx.columns, dtype=str))
Z = np.load(cf, allow_pickle=False); X0, lines, genes = Z["X"], Z["lines"], Z["genes"]
ok = ~np.isnan(X0).any(0); X0, genes = X0[:, ok], genes[ok]
sd = X0.std(0); order = np.argsort(-sd)
keep = set(order[:12000].tolist()) | {int(np.where(genes == g)[0][0]) for g in TARGET if g in set(genes)}
keep = np.array(sorted(keep)); Xg, gk = X0[:, keep], genes[keep]
mu_all, sd_all = Xg.mean(0), Xg.std(0) + 1e-6
nL, nG = Xg.shape; print("matrix", nL, "lines x", nG, "genes", flush=True)
rng = np.random.default_rng(36); blocks = rng.permutation(nG) % 10
fold = rng.permutation(nL) % 5
class DAE(torch.nn.Module):
    def __init__(s, n):
        super().__init__()
        s.enc = torch.nn.Sequential(torch.nn.Linear(n, 512), torch.nn.ReLU(), torch.nn.Dropout(0.1), torch.nn.Linear(512, 64), torch.nn.ReLU())
        s.dec = torch.nn.Sequential(torch.nn.Linear(64, 512), torch.nn.ReLU(), torch.nn.Dropout(0.1), torch.nn.Linear(512, n))
    def forward(s, x): return s.dec(s.enc(x))
def train(Xtr, seed, epochs=60, p_hide=0.25):
    torch.manual_seed(seed); g = torch.Generator().manual_seed(seed)
    net = DAE(Xtr.shape[1]); opt = torch.optim.Adam(net.parameters(), lr=1e-3, weight_decay=1e-5); T = torch.tensor(Xtr)
    for ep in range(epochs):
        net.train(); perm = torch.randperm(len(T), generator=g)
        for i in range(0, len(T), 32):
            xb = T[perm[i:i + 32]]; mask = torch.rand(xb.shape, generator=g) < p_hide
            pred = net(xb.masked_fill(mask, 0.0)); loss = ((pred - xb) ** 2)[mask].mean()
            opt.zero_grad(); loss.backward(); opt.step()
    net.eval(); return net
t0 = time.time(); SEEDS = 5
E = np.zeros_like(Xg)                          # expected value of each gene in each line, from networks not trained on that line, with the gene hidden
for f in range(5):
    tr, te = fold != f, fold == f
    mu, s_ = Xg[tr].mean(0), Xg[tr].std(0) + 1e-6
    Xtr, Xte = (Xg[tr] - mu) / s_, (Xg[te] - mu) / s_
    acc = np.zeros(Xte.shape, np.float32)
    for seed in range(SEEDS):
        net = train(Xtr.astype(np.float32), 100 * f + seed)
        with torch.inference_mode():
            for b in range(10):
                xin = Xte.copy(); xin[:, blocks == b] = 0.0
                acc[:, blocks == b] += net(torch.tensor(xin.astype(np.float32))).numpy()[:, blocks == b] / SEEDS
    E[te] = acc * s_ + mu
    print(f"fold {f} done {time.time() - t0:.0f} s", flush=True)
Res = Xg - E; rsd = Res.std(0) + 1e-6; Zr = Res / rsd
r2_gene = 1 - (Res ** 2).sum(0) / ((Xg - Xg.mean(0)) ** 2).sum(0)
np.savez_compressed(cache / "expected_log2ntpm_cv.npz", E=E.astype(np.float32), lines=lines, genes=gk)
# label-free evaluation on the claim table of step 19
from sklearn.metrics import roc_auc_score
claims = pd.read_excel(REV / "inputs/impossible_proteins/supplementary_file_1.xlsx", sheet_name="List of Erroneous Claims")
claims["gene"] = claims.protein.map(PM); claims["line"] = claims.cell_line.replace({"Jurkat": "JURKAT"})
ncl = claims.groupby(["gene", "line"]).size().rename("n_claims")
li = {l: i for i, l in enumerate(lines)}; gi = {g: i for i, g in enumerate(gk)}
rows = []
for g in TARGET:
    j = gi[g]; v = Xg[:, j]; med = np.median(v); mad = np.median(np.abs(v - med)) * 1.4826 + 1e-6
    for l, i in li.items():
        rows.append(dict(gene=g, line=l, log2_nTPM=float(v[i]), nTPM=float(2 ** v[i] - 1), within_gene_pct=float((v < v[i]).mean()), within_gene_z=float((v[i] - med) / mad),
                         gene_loss_freq=float((v < 1).mean()), nn_expected_log2=float(E[i, j]), nn_residual=float(Res[i, j]), nn_residual_z=float(Zr[i, j]),
                         y=int((g, l) in ncl.index), n_claims=int(ncl.get((g, l), 0))))
D = pd.DataFrame(rows); assert D.y.sum() == len(ncl)
D.to_csv(out / "claim_table_with_neural_expected_expression.tsv", sep="\t", index=False)
y = D.y.to_numpy(); w = np.where(D.n_claims > 0, D.n_claims, 1)
def evals(score, name, kind):
    s = np.asarray(score, float); thr = np.quantile(s[y == 0], 0.90)
    return dict(score=name, kind=kind, AUC=roc_auc_score(y, s), AUC_claim_weighted=roc_auc_score(y, s, sample_weight=w),
                sensitivity_at_10pct=float((s[y == 1] >= thr).mean()), claim_weighted_sensitivity_at_10pct=float(np.average(s[y == 1] >= thr, weights=w[y == 1])))
L = [evals(-D.log2_nTPM, "low RNA level (log2 nTPM, lower = more suspicious)", "label-free rule"),
     evals(-D.within_gene_pct, "low within-protein percentile", "label-free rule"),
     evals(-D.nn_residual, "neural residual (observed - expected)", "label-free neural"),
     evals(-D.nn_residual_z, "neural residual z", "label-free neural"),
     evals(-(D.nn_residual_z.rank(pct=True) + D.within_gene_pct.rank(pct=True)), "neural residual z + percentile (rank average)", "label-free neural")]
# RNA < 1 nTPM rule at its own flag rate
low = (D.nTPM < 1).to_numpy()
L.append(dict(score="RNA < 1 nTPM (rule; own flag rate)", kind="label-free rule", AUC=np.nan, AUC_claim_weighted=np.nan, flag_rate_reference=float(low[y == 0].mean()),
              sensitivity_at_10pct=float(low[y == 1].mean()), claim_weighted_sensitivity_at_10pct=float(np.average(low[y == 1], weights=w[y == 1]))))
LF = pd.DataFrame(L)
# the residual as an extra feature of the supervised claim models (leave-one-protein-out)
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler
FE = {"expression_only": ["log2_nTPM", "within_gene_pct", "within_gene_z", "gene_loss_freq"],
      "expression + neural residual": ["log2_nTPM", "within_gene_pct", "within_gene_z", "gene_loss_freq", "nn_residual", "nn_residual_z"]}
sup = []; P_keep = {}
for fs_name, fs in FE.items():
    for kind in ["logistic", "boosting", "neural network"]:
        P = np.zeros(len(D)); nrep = 5 if kind == "neural network" else 1
        for seed in range(nrep):
            p = np.full(len(D), np.nan); rg = np.random.default_rng(seed)
            for gval in D.gene.unique():
                te = (D.gene == gval).to_numpy(); tr = ~te; sc = StandardScaler().fit(D.loc[tr, fs]); Xtr = sc.transform(D.loc[tr, fs]); ytr = y[tr]
                if kind == "logistic": m = LogisticRegression(C=0.5, class_weight="balanced", max_iter=2000).fit(Xtr, ytr)
                elif kind == "boosting": m = GradientBoostingClassifier(n_estimators=150, max_depth=2, learning_rate=0.05, subsample=0.8, random_state=0).fit(Xtr, ytr, sample_weight=np.where(ytr == 1, (ytr == 0).sum() / ytr.sum(), 1.0))
                else:
                    pos = np.where(ytr == 1)[0]; extra = rg.choice(pos, size=(ytr == 0).sum() - len(pos), replace=True)
                    m = MLPClassifier(hidden_layer_sizes=(16, 8), alpha=1e-2, max_iter=500, early_stopping=True, random_state=seed).fit(np.vstack([Xtr, Xtr[extra]]), np.concatenate([ytr, ytr[extra]]))
                p[te] = m.predict_proba(sc.transform(D.loc[te, fs]))[:, 1]
            P += p / nrep
        r = evals(P, f"{kind}: {fs_name}", "supervised (leave-one-protein-out)"); r["features"] = fs_name; r["model"] = kind; sup.append(r); P_keep[(fs_name, kind)] = P
SU = pd.DataFrame(sup)
# ensemble of the three learners (rank average), expression + neural residual
ens = np.mean([pd.Series(P_keep[("expression + neural residual", k)]).rank(pct=True) for k in ["logistic", "boosting", "neural network"]], axis=0)
r = evals(ens, "ensemble (logistic + boosting + neural network; rank average): expression + neural residual", "supervised (leave-one-protein-out)"); r["features"] = "expression + neural residual"; r["model"] = "ensemble"; SU = pd.concat([SU, pd.DataFrame([r])])
ens0 = np.mean([pd.Series(P_keep[("expression_only", k)]).rank(pct=True) for k in ["logistic", "boosting", "neural network"]], axis=0)
r = evals(ens0, "ensemble (logistic + boosting + neural network; rank average): expression_only", "supervised (leave-one-protein-out)"); r["features"] = "expression_only"; r["model"] = "ensemble"; SU = pd.concat([SU, pd.DataFrame([r])])
LF.to_csv(out / "label_free_scores.tsv", sep="\t", index=False); SU.to_csv(out / "supervised_with_neural_feature.tsv", sep="\t", index=False)
D.assign(**{f"p_{k.replace(' ', '_')}_{f.split()[0]}": P_keep[(f, k)] for f, k in P_keep}, p_ensemble=ens).to_csv(out / "claim_level_scores.tsv", sep="\t", index=False)
# workload: share of all gene x line pairs flagged by the label-free neural score at its 10% reference threshold
thr_z = float(np.quantile(D.nn_residual_z[y == 0], 0.10))   # z below this flags 10% of reference claims
per_protein = pd.DataFrame(dict(gene=gk, recon_R2=r2_gene, pct_lines_flagged_at_ref_thr=100 * (Zr < thr_z).mean(0)))
per_protein.to_csv(out / "per_gene_reconstruction_and_flag_rate.tsv.gz", sep="\t", index=False)
S = dict(n_lines=int(nL), n_genes_modelled=int(nG), median_gene_R2_cv=float(np.median(r2_gene)), target_gene_R2={g: float(r2_gene[gi[g]]) for g in TARGET},
         z_threshold_10pct_reference=thr_z, pct_all_gene_line_pairs_flagged_at_threshold=100 * float((Zr < thr_z).mean()), seconds=round(time.time() - t0),
         label_free=LF.to_dict("records"), supervised=SU.to_dict("records"))
(out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
pd.set_option("display.width", 250); print(LF.round(3).to_string()); print(SU.drop(columns=["score"]).round(3).to_string()); print({k: v for k, v in S.items() if k not in ("label_free", "supervised")})
