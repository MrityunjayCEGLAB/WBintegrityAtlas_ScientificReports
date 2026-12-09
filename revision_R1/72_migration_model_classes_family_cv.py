"""Step 72: migration model: confidence intervals by protein class, and cross-validation grouped by UniProt protein family.

(1) For the cross-validated predictions of step 35 (7,648 PUMBA proteins; folds grouped by gene-symbol stem), the share predicted within 10% of the
    measured gel mass is given with a 95% bootstrap interval (2,000 resamples of gene-stem groups) for the theoretical mass, gradient boosting (17
    features) and the deployed ensemble (gradient boosting averaged with the ESM-2 neural network), overall and for each protein class of step 24.
(2) Sensitivity to the grouping: the gradient-boosting model and the ESM-2 neural network (5 seeds) are retrained with five folds that keep every member of a
    UniProt protein family ('Belongs to the ... family') in one fold, so that paralogues are never split between training and test; proteins without a
    family annotation keep their gene-stem group. Same features, hyperparameters and metric as step 35.
Outputs: results/72_migration_classes_family_cv/ (class_intervals.tsv, family_grouped_cv.tsv, summary.json)."""
import sys, json, warnings; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); warnings.filterwarnings("ignore")
from pathlib import Path
from sklearn.neural_network import MLPRegressor
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
HERE = Path(__file__).parent
src24 = open(HERE / "24_migration_classes_relative_tolerance.py").read(); g24 = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(src24[: src24.index('pred = {"ridge"')], g24)
X, y, groups, P, np, pd, RES = g24["X"], g24["y"], g24["groups"], g24["P"], g24["np"], g24["pd"], g24["RES"]
OUT = RES / "72_migration_classes_family_cv"; OUT.mkdir(parents=True, exist_ok=True)
from common import REV; rng = np.random.default_rng(72)
CV = pd.read_csv(RES / "35_neural_migration_model/predictions_cv.tsv.gz", sep="\t")
assert list(CV.acc) == list(P.acc)
obs, th = P.obs.to_numpy(float), P.mw_kda.to_numpy(float)
hit = {"theoretical": np.abs(obs / th - 1) <= 0.10, "gradient boosting": np.abs(obs / (th * 2 ** CV.pred_l2r_cv_a.to_numpy()) - 1) <= 0.10,
       "ensemble (deployed)": np.abs(obs / (th * 2 ** CV.pred_l2r_cv_f.to_numpy()) - 1) <= 0.10}
ug = np.unique(groups); gi = {g: np.where(groups == g)[0] for g in ug}


def boot(mask, R=2000):
    idx_g = [g for g in ug if mask[gi[g]].any()]; out = {k: [] for k in hit}
    sub = {g: gi[g][mask[gi[g]]] for g in idx_g}
    for _ in range(R):
        s = np.concatenate([sub[g] for g in rng.choice(idx_g, len(idx_g), replace=True)])
        for k, h in hit.items(): out[k].append(100 * h[s].mean())
    return {k: (float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))) for k, v in out.items()}


CL = {"all proteins": np.ones(len(P), bool)}; CL.update({k: np.asarray(v, bool) for k, v in g24["CLASSES"].items()})
rows = []
for cname, m in CL.items():
    if m.sum() < 30: continue
    ci = boot(m)
    for k, h in hit.items(): rows.append(dict(protein_class=cname, n=int(m.sum()), method=k, pct_within10=round(100 * float(h[m].mean()), 1), ci_lo=round(ci[k][0], 1), ci_hi=round(ci[k][1], 1)))
CI = pd.DataFrame(rows); CI.to_csv(OUT / "class_intervals.tsv", sep="\t", index=False); print(CI.to_string(index=False), flush=True)

# (2) folds grouped by UniProt protein family
fam = pd.read_csv(REV / "inputs/uniprot_families/human_UP000005640_families.tsv.gz", sep="\t", dtype=str).fillna("")
f_of = {a: f.split(";")[0].strip() for a, f in zip(fam.Entry, fam["Protein families"]) if f.strip()}
fg = np.array([("FAM:" + f_of[a]) if a in f_of else ("STEM:" + str(g)) for a, g in zip(P.acc, groups)])
n_fam = int(sum(x.startswith("FAM:") for x in fg)); print("proteins with a family:", n_fam, "of", len(fg), "| groups:", len(set(fg)), flush=True)
EMB = RES / "34_esm2_embeddings"; Eall = np.load(EMB / "embeddings_esm2_t12_35M_human.npy").astype(np.float32); accs = (EMB / "accessions.txt").read_text().split()
if (EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").exists():
    Eall = np.vstack([Eall, np.load(EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").astype(np.float32)]); accs += (EMB / "accessions_atlas_extra.txt").read_text().split()
ix = {a: i for i, a in enumerate(accs)}; Emb = Eall[[ix[a] for a in P.acc]]
def zs(a, tr): mu, sd = a[tr].mean(0), a[tr].std(0) + 1e-6; return (a - mu) / sd
def mlp(seed): return MLPRegressor(hidden_layer_sizes=(256, 64), alpha=1e-1, learning_rate_init=1e-3, max_iter=400, early_stopping=True, validation_fraction=0.1, n_iter_no_change=20, random_state=seed)
pa, pd_ = np.zeros(len(y)), np.zeros(len(y))
for f, (tr, te) in enumerate(GroupKFold(5).split(X, y, fg)):
    Xz = zs(X, tr); XE = np.hstack([zs(Emb, tr), Xz])
    pa[te] = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X[tr], y[tr]).predict(X[te])
    for s in range(5): pd_[te] += mlp(s).fit(XE[tr], y[tr]).predict(XE[te]) / 5
    print("family-grouped fold", f, "done", flush=True)
pf = (pa + pd_) / 2
H2 = {"theoretical": hit["theoretical"], "gradient boosting": np.abs(obs / (th * 2 ** pa) - 1) <= 0.10, "neural network (ESM-2)": np.abs(obs / (th * 2 ** pd_) - 1) <= 0.10,
      "ensemble (deployed)": np.abs(obs / (th * 2 ** pf) - 1) <= 0.10}
H1 = {"gradient boosting": hit["gradient boosting"], "neural network (ESM-2)": np.abs(obs / (th * 2 ** CV.pred_l2r_cv_d.to_numpy()) - 1) <= 0.10, "ensemble (deployed)": hit["ensemble (deployed)"]}
ufg = np.unique(fg); gfi = {g: np.where(fg == g)[0] for g in ufg}
def boot_family(h, R=2000):
    v = [100 * h[np.concatenate([gfi[g] for g in rng.choice(ufg, len(ufg), replace=True)])].mean() for _ in range(R)]; return float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))
fr = []
for k, h in H2.items():
    lo, hi = boot_family(h); fr.append(dict(method=k, pct_within10_family_grouped=round(100 * float(h.mean()), 1), ci_lo=round(lo, 1), ci_hi=round(hi, 1),
                                      pct_within10_stem_grouped=round(100 * float(H1[k].mean()), 1) if k in H1 else round(100 * float(h.mean()), 1)))
FR = pd.DataFrame(fr); FR.to_csv(OUT / "family_grouped_cv.tsv", sep="\t", index=False); print(FR.to_string(index=False))
json.dump(dict(n=int(len(P)), n_with_family=n_fam, n_groups_family=int(len(ufg)), class_intervals=rows, family_grouped=fr), open(OUT / "summary.json", "w"), indent=1, default=float)
