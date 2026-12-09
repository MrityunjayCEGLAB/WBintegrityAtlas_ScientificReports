"""Step 35: neural migration model, predicting where a protein runs on a gel from its sequence with a protein language model.

Step 24 B predicts the migration shift log2(observed PUMBA mass / theoretical mass) of 7,648 reproducibly measured human proteins from 17 hand-made
sequence/annotation features (gradient boosting; deployed for the 13,004 unmeasured proteins). Here the same target, proteins and folds
(5-fold, grouped by gene-symbol stem so that homologues are never split between training and test) are used to compare:
  (a) gradient boosting, 17 features                                [step 24]
  (b) neural network (MLP), 17 features                              [step 31]
  (c) linear probe: ridge regression on the ESM-2 embedding + 17 features
  (d) neural network (MLP) on the ESM-2 embedding (step 34; 480 numbers learnt by the language model) + 17 features
  (e) gradient boosting on the first 64 principal components of the embedding + 17 features
  (f) ensemble: mean of (a) and (d)
Neural networks: scikit-learn MLPRegressor, ReLU, Adam, L2 penalty, early stopping on an internal 10% split, 5 seeds averaged.
The primary metric (fixed in advance, as in step 24) is the share of proteins whose predicted apparent mass is within 10% of the measured one.
The model with the best cross-validated primary metric is refitted on all 7,648 proteins and predicts an apparent mass for every human protein,
with an 80% interval from its cross-validated residuals. Both prediction files are kept, so the atlas can be switched (step 28: WB_APPARENT_PREDICTOR).
Outputs: results/35_neural_migration_model/
"""
import sys, json, warnings; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); warnings.filterwarnings("ignore")
from pathlib import Path
from sklearn.neural_network import MLPRegressor
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.decomposition import PCA
from sklearn.model_selection import GroupKFold
from scipy.stats import spearmanr
HERE = Path(__file__).parent
mig_src = open(HERE / "24_migration_classes_relative_tolerance.py").read(); mig_ns = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(mig_src[: mig_src.index('pred = {"ridge"')], mig_ns)
X, y, groups, P, np, pd, RES = mig_ns["X"], mig_ns["y"], mig_ns["groups"], mig_ns["P"], mig_ns["np"], mig_ns["pd"], mig_ns["RES"]
out = RES / "35_neural_migration_model"; out.mkdir(parents=True, exist_ok=True)
EMB = RES / "34_esm2_embeddings"; TAG = (sys.argv[1] if len(sys.argv) > 1 else "esm2_t12_35M")
Eall = np.load(EMB / f"embeddings_{TAG}_human.npy").astype(np.float32); accs = (EMB / "accessions.txt").read_text().split()
if (EMB / f"embeddings_{TAG}_atlas_extra.npy").exists():   # 9 atlas proteins absent from the current UniProt release (step 34b)
    Eall = np.vstack([Eall, np.load(EMB / f"embeddings_{TAG}_atlas_extra.npy").astype(np.float32)]); accs += (EMB / "accessions_atlas_extra.txt").read_text().split()
ix = {a: i for i, a in enumerate(accs)}
assert all(a in ix for a in P.acc), "embedding missing for a PUMBA protein"
Emb = Eall[[ix[a] for a in P.acc]]
obs, th = P.obs.to_numpy(), P.mw_kda.to_numpy(); big = np.abs(P.D.to_numpy()) > 20
folds = list(GroupKFold(5).split(X, y, groups))
def zs(a, tr): mu, sd = a[tr].mean(0), a[tr].std(0) + 1e-6; return (a - mu) / sd
def mlp(seed, hidden): return MLPRegressor(hidden_layer_sizes=hidden, alpha=1e-1 if hidden[0] > 64 else 1e-2, learning_rate_init=1e-3, max_iter=400, early_stopping=True,
                                          validation_fraction=0.1, n_iter_no_change=20, random_state=seed)
pred = {k: np.zeros(len(y)) for k in ["a", "b", "c", "d", "e"]}
for f, (tr, te) in enumerate(folds):
    Xz = zs(X, tr); Ez = zs(Emb, tr); XE = np.hstack([Ez, Xz])
    pred["a"][te] = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X[tr], y[tr]).predict(X[te])
    pred["c"][te] = RidgeCV(alphas=np.logspace(-1, 4, 11)).fit(XE[tr], y[tr]).predict(XE[te])
    pc = PCA(64, random_state=0).fit(Ez[tr]); XP = np.hstack([pc.transform(Ez), X])
    pred["e"][te] = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(XP[tr], y[tr]).predict(XP[te])
    for seed in range(5):
        pred["b"][te] += mlp(seed, (32, 16)).fit(Xz[tr], y[tr]).predict(Xz[te]) / 5
        pred["d"][te] += mlp(seed, (256, 64)).fit(XE[tr], y[tr]).predict(XE[te]) / 5
    print("fold", f, "done", flush=True)
pred["f"] = (pred["a"] + pred["d"]) / 2
NAMES = {"a": "gradient boosting, 17 features (deployed until now)", "b": "neural network, 17 features", "c": "ridge (linear probe), ESM-2 embedding + 17 features",
         "d": "neural network, ESM-2 embedding + 17 features", "e": "gradient boosting, ESM-2 (64 PCs) + 17 features", "f": "ensemble: gradient boosting (17 features) averaged with a neural network on the ESM-2 embedding + 17 features"}
rows = []
for k, p in pred.items():
    adj = th * 2 ** p; res = y - p; lo, hi = np.percentile(res, [10, 90])
    rows.append(dict(key=k, model=NAMES[k], n=len(y), R2=float(1 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2)), spearman=float(spearmanr(y, p)[0]),
                     pct_within10_theoretical=100 * float(np.mean(np.abs(obs / th - 1) <= 0.10)), pct_within10_predicted=100 * float(np.mean(np.abs(obs / adj - 1) <= 0.10)),
                     pct_within20_predicted=100 * float(np.mean(np.abs(obs / adj - 1) <= 0.20)), median_abs_error_pct=100 * float(np.median(np.abs(obs / adj - 1))),
                     pct_direction_correct_absD_gt20=100 * float(np.mean(np.sign(p[big]) == np.sign(y[big]))),
                     pct_absD_gt20_brought_within20=100 * float(np.mean(np.abs(obs[big] / adj[big] - 1) <= 0.20)),
                     interval80_width_log2=float(hi - lo), interval80_width_pct=100 * float(2 ** hi / 2 ** lo - 1)))
T = pd.DataFrame(rows)
# bootstrap (over gene-stem groups) of the difference in the primary metric between each model and the deployed model (a)
rng = np.random.default_rng(35); ug = np.unique(groups); gidx = {g: np.where(groups == g)[0] for g in ug}
hit = {k: (np.abs(obs / (th * 2 ** p) - 1) <= 0.10).astype(float) for k, p in pred.items()}
diffs = {k: [] for k in pred}
for b in range(1000):
    s = np.concatenate([gidx[g] for g in rng.choice(ug, len(ug), replace=True)])
    for k in pred: diffs[k].append(100 * (hit[k][s].mean() - hit["a"][s].mean()))
T["diff_within10_vs_a_pp"] = [100 * (hit[k].mean() - hit["a"].mean()) for k in T.key]
T["diff_ci95_lo"] = [np.percentile(diffs[k], 2.5) for k in T.key]; T["diff_ci95_hi"] = [np.percentile(diffs[k], 97.5) for k in T.key]
T.to_csv(out / "migration_models_cv.tsv", sep="\t", index=False)
# accuracy per protein class, to show where the language model helps
CL = mig_ns["CLASSES"]; pc_rows = []
for cname, msk in CL.items():
    m = np.asarray(msk, bool)
    if m.sum() < 30: continue
    r = dict(group=cname, n=int(m.sum()))
    for k in ["a", "d", "f"]: r[f"pct_within10_{k}"] = 100 * float(hit[k][m].mean())
    r["pct_within10_theoretical"] = 100 * float(np.mean(np.abs(obs[m] / th[m] - 1) <= 0.10)); pc_rows.append(r)
pd.DataFrame(pc_rows).to_csv(out / "accuracy_by_protein_class.tsv", sep="\t", index=False)
P.assign(**{f"pred_l2r_cv_{k}": pred[k] for k in pred})[["g", "acc", "mw_kda", "obs", "D", "l2r"] + [f"pred_l2r_cv_{k}" for k in pred]].to_csv(out / "predictions_cv.tsv.gz", sep="\t", index=False)
# best model by the primary metric, refitted to predict every human protein
best = T.sort_values("pct_within10_predicted", ascending=False).iloc[0].key
df = mig_ns["df"]; XA_src = mig_src[mig_src.index("SFa = pd.DataFrame"): mig_src.index("pa = full.predict(XA)")]
gF = dict(mig_ns); exec(XA_src, gF); XA = gF["XA"]
EA = Eall[[ix[a] for a in df.acc]]
mu, sd = X.mean(0), X.std(0) + 1e-6; emu, esd = Emb.mean(0), Emb.std(0) + 1e-6
XEz, XEAz = np.hstack([(Emb - emu) / esd, (X - mu) / sd]), np.hstack([(EA - emu) / esd, (XA - mu) / sd])
fa = lambda: HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X, y).predict(XA)
fd = lambda: np.mean([mlp(s, (256, 64)).fit(XEz, y).predict(XEAz) for s in range(5)], axis=0)
if best == "a": pa = fa()
elif best == "d": pa = fd()
elif best == "f": pa = (fa() + fd()) / 2
elif best == "c": pa = RidgeCV(alphas=np.logspace(-1, 4, 11)).fit(XEz, y).predict(XEAz)
elif best == "b": pa = np.mean([mlp(s, (32, 16)).fit((X - mu) / sd, y).predict((XA - mu) / sd) for s in range(5)], axis=0)
else:
    pc = PCA(64, random_state=0).fit((Emb - emu) / esd)
    pa = HistGradientBoostingRegressor(max_iter=500, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(np.hstack([pc.transform((Emb - emu) / esd), X]), y).predict(np.hstack([pc.transform((EA - emu) / esd), XA]))
res_cv = y - pred[best]; lo, hi = np.percentile(res_cv, [10, 90])
Fdf = pd.DataFrame(dict(accession=df.accession, gene=df.gene_primary, mw_kda=df.mw_kda, pred_apparent_kda=df.mw_kda * 2 ** pa, pred_lo80_kda=df.mw_kda * 2 ** (pa + lo),
                        pred_hi80_kda=df.mw_kda * 2 ** (pa + hi), measured_in_pumba=df.acc.isin(P.acc)))
Fdf.to_csv(out / "F_predicted_apparent_mass_human_neural.tsv.gz", sep="\t", index=False)
old = pd.read_csv(RES / "24_migration_classes/F_predicted_apparent_mass_human.tsv.gz", sep="\t")
cmp = np.log2(Fdf.pred_apparent_kda.to_numpy() / old.pred_apparent_kda.to_numpy())
S = dict(embedding=TAG, best_model=best, best_model_name=NAMES[best], table=T.drop(columns=[]).to_dict("records"), residual_log2_p10=float(lo), residual_log2_p90=float(hi),
         coverage80_cv=float(np.mean((res_cv >= lo) & (res_cv <= hi))), n_predicted=len(Fdf),
         median_abs_change_vs_deployed_pct=100 * float(np.median(np.abs(2 ** cmp - 1))), pct_changed_more_than_5pct=100 * float(np.mean(np.abs(2 ** cmp - 1) > 0.05)))
(out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
pd.set_option("display.width", 250); print(T.drop(columns=["model"]).round(3).to_string()); print(pd.DataFrame(pc_rows).round(1).to_string()); print("best:", best, NAMES[best]); print({k: v for k, v in S.items() if k != "table"})
