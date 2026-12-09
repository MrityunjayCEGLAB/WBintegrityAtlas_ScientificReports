"""Step 31: neural-network models compared with the deployed classical models.

The study uses three trained models, all cross-validated: (i) claim-implausibility model (step 19; logistic regression and gradient boosting;
leave-one-protein-out), (ii) migration-shift predictor (step 24 B; ridge and gradient boosting; 5-fold grouped by gene-symbol stem), (iii) source-ranking
model (step 16; logistic; leave-one-document-out).  Here a multilayer perceptron (scikit-learn MLP, ReLU, adam, L2 penalty, early stopping; 5 seeds
averaged) is trained with exactly the same features, folds and metrics for (i) and (ii).  (iii) has 36 training pairs, too few for a neural network.
Outputs: results/31_neural_models/
"""
import sys, json, warnings; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); warnings.filterwarnings("ignore")
from pathlib import Path
from sklearn.neural_network import MLPClassifier, MLPRegressor
from sklearn.model_selection import GroupKFold
from scipy.stats import spearmanr
HERE = Path(__file__).parent
# (i) claim model: the step-19 table D and FEATS are rebuilt by executing the data section of that script
claim_src = open(HERE / "19_claim_plausibility_model.py").read(); claim_ns = {"__file__": str(HERE / "19_claim_plausibility_model.py")}
exec(claim_src[: claim_src.index("res, preds = [], {}")], claim_ns)
D, FEATS, StandardScaler, roc_auc_score = claim_ns["D"], claim_ns["FEATS"], claim_ns["StandardScaler"], claim_ns["roc_auc_score"]
np, pd, RES = claim_ns["np"], claim_ns["pd"], claim_ns["RES"]
out = RES / "31_neural_models"; out.mkdir(parents=True, exist_ok=True)
rows = []
for fs_name in ["expression_only", "combined_expression+MW", "MW_only"]:
    fs = FEATS[fs_name]; P = np.zeros(len(D)); grp = D.gene
    for seed in range(5):
        p = np.full(len(D), np.nan); rng = np.random.default_rng(seed)
        for gval in grp.unique():
            te = (grp == gval).to_numpy(); tr = ~te
            if D.y[tr].nunique() < 2: continue
            sc = StandardScaler().fit(D.loc[tr, fs]); Xtr = sc.transform(D.loc[tr, fs]); ytr = D.y[tr].to_numpy()
            pos = np.where(ytr == 1)[0]; extra = rng.choice(pos, size=(ytr == 0).sum() - len(pos), replace=True)   # oversample positives (MLP has no class weights)
            Xb, yb = np.vstack([Xtr, Xtr[extra]]), np.concatenate([ytr, ytr[extra]])
            m = MLPClassifier(hidden_layer_sizes=(16, 8), alpha=1e-2, max_iter=500, early_stopping=True, random_state=seed).fit(Xb, yb)
            p[te] = m.predict_proba(sc.transform(D.loc[te, fs]))[:, 1]
        P += p / 5
    ok = ~np.isnan(P); y = D.y.to_numpy()[ok]; pp = P[ok]; nc = D.n_claims.to_numpy()[ok]; w = np.where(nc > 0, nc, 1)
    thr = np.quantile(pp[y == 0], 0.90)
    rows.append(dict(task="claim implausibility (230 claims; leave-one-protein-out)", features=fs_name, model="neural network (MLP 16-8, 5 seeds)", AUC=roc_auc_score(y, pp),
                     AUC_claim_weighted=roc_auc_score(y, pp, sample_weight=w), claim_weighted_sensitivity_at_10pct_flag_rate=float(np.average(pp[y == 1] >= thr, weights=w[y == 1]))))
claim_cv = pd.read_csv(RES / "19_claim_plausibility/cv_performance.tsv", sep="\t"); claim_cv = claim_cv[claim_cv.cv == "leave_one_protein_out"]
for r in claim_cv.itertuples():
    rows.append(dict(task="claim implausibility (230 claims; leave-one-protein-out)", features=r.features, model=r.model + " (step 19)", AUC=r.AUC, AUC_claim_weighted=r.AUC_claim_weighted,
                     claim_weighted_sensitivity_at_10pct_flag_rate=r.claim_weighted_sensitivity_at_10pct_flag_rate))
# (ii) migration-shift predictor: P, X, y and groups of step 24 are rebuilt by executing the data section of that script
mig_src = open(HERE / "24_migration_classes_relative_tolerance.py").read(); mig_ns = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(mig_src[: mig_src.index('pred = {"ridge"')], mig_ns)
X, y, groups, pumba = mig_ns["X"], mig_ns["y"], mig_ns["groups"], mig_ns["P"]
pm = np.zeros(len(y))
for seed in range(5):
    p = np.zeros(len(y))
    for tr, te in GroupKFold(5).split(X, y, groups):
        mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-9
        p[te] = MLPRegressor(hidden_layer_sizes=(32, 16), alpha=1e-2, max_iter=800, early_stopping=True, random_state=seed).fit((X[tr] - mu) / sd, y[tr]).predict((X[te] - mu) / sd)
    pm += p / 5
obs, th = pumba.obs.to_numpy(), pumba.mw_kda.to_numpy(); adj = th * 2 ** pm
mig = [dict(task="migration shift (7,648 PUMBA proteins; 5-fold grouped)", features="sequence + UniProt annotations (17)", model="neural network (MLP 32-16, 5 seeds)",
            R2=float(1 - np.sum((y - pm) ** 2) / np.sum((y - y.mean()) ** 2)), spearman=float(spearmanr(y, pm)[0]),
            pct_within10_predicted=100 * float(np.mean(np.abs(obs / adj - 1) <= 0.10)), pct_within10_theoretical=100 * float(np.mean(np.abs(obs / th - 1) <= 0.10)))]
B = pd.read_csv(RES / "24_migration_classes/B_deviation_prediction_cv.tsv", sep="\t")
for r in B.itertuples():
    mig.append(dict(task="migration shift (7,648 PUMBA proteins; 5-fold grouped)", features="sequence + UniProt annotations (17)", model={"ridge": "ridge regression", "gbm": "gradient boosting"}[r.model] + " (step 24)",
                    R2=r.R2, spearman=r.spearman, pct_within10_predicted=r.pct_within10_predicted, pct_within10_theoretical=r.pct_within10_theoretical))
T1, T2 = pd.DataFrame(rows), pd.DataFrame(mig)
T1.to_csv(out / "claim_model_neural_vs_classical.tsv", sep="\t", index=False); T2.to_csv(out / "migration_model_neural_vs_classical.tsv", sep="\t", index=False)
(out / "summary.json").write_text(json.dumps(dict(claim=T1.to_dict("records"), migration=T2.to_dict("records")), indent=1, default=float))
pd.set_option("display.width", 250); print(T1.round(3).to_string()); print(T2.round(3).to_string())
