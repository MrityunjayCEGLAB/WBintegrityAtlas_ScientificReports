"""Step 19: claim-level model of the probability that a western-blot claim (protein X detected in cell line L) is impossible.

Combines the sample context with the molecular-weight crowding of the atlas.

Ground truth (public): the 230 documented erroneous claims of S. David (preprint; Zenodo 10.5281/zenodo.23498482, CC BY 4.0) = 25 distinct
(protein, cell line) combinations in which the cell line carries a deletion/inactivating mutation of the gene (positives).
Comparators (negatives): the same 10 proteins in every other Human Protein Atlas cell line (1,206 lines). These are 'unselected' claims, not
verified-correct claims; a few are truly deficient lines, so measured specificity is a lower bound.

Features of a claim (X, L), all computable by an editor from public data:
  log2(nTPM+1) of X in L; within-gene percentile of that level across all lines; within-gene robust z-score; fraction of lines in which X is
  < 1 nTPM (how often the gene is lost); and the atlas MW features of X: effective-candidate-number percentile and high-priority flag.
Models: L2-logistic regression and gradient boosting; leave-one-protein-out cross-validation (the model never sees the test protein), and
leave-one-cell-line-out as a second scheme. Units: distinct (protein, cell line) combinations; claim-weighted metrics also reported.
Outputs: results/19_claim_plausibility/
"""
import sys, zipfile, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, average_precision_score
import warnings; warnings.filterwarnings("ignore")
out = RES / "19_claim_plausibility"; out.mkdir(parents=True, exist_ok=True); INP = REV / "inputs"
PM = {"VHL": "VHL", "STK11": "STK11", "STAT3": "STAT3", "PTEN": "PTEN", "ATG5": "ATG5", "BAX": "BAX", "caspase-3": "CASP3", "p16-INK4a": "CDKN2A", "p53": "TP53", "E-cadherin": "CDH1"}
claims = pd.read_excel(INP / "impossible_proteins/supplementary_file_1.xlsx", sheet_name="List of Erroneous Claims")
claims["gene"] = claims.protein.map(PM); claims["line"] = claims.cell_line.replace({"Jurkat": "JURKAT"})
ncl = claims.groupby(["gene", "line"]).size().rename("n_claims")
atlas_all = load_atlas("human"); A1 = atlas_all.assign(g=atlas_all.gene_primary.fillna("").str.upper()).drop_duplicates("g").set_index("g")
ecnp = A1.mw_effective_candidate_number.rank(pct=True)
with zipfile.ZipFile(INP / "hpa_rna_celline.tsv.zip") as z: cl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
cl = cl[cl["Gene name"].isin(set(PM.values()))]
M = cl.pivot_table(index="Cell line", columns="Gene name", values="nTPM", aggfunc="max")
rows = []
for g in PM.values():
    v = M[g].dropna(); lv = np.log2(v + 1); med = lv.median(); mad = (lv - med).abs().median() * 1.4826 + 1e-6
    for line, x in v.items():
        rows.append(dict(gene=g, line=line, nTPM=x, log2_nTPM=np.log2(x + 1), within_gene_pct=float((v < x).mean()), within_gene_z=(np.log2(x + 1) - med) / mad,
                         gene_loss_freq=float((v < 1).mean()), mw_ecn_pct=float(ecnp[g]), mw_high=float(A1.at[g, "audit_priority"] == "high"),
                         y=int((g, line) in ncl.index), n_claims=int(ncl.get((g, line), 0))))
D = pd.DataFrame(rows); assert D.y.sum() == len(ncl), (D.y.sum(), len(ncl))
FEATS = {"MW_only": ["mw_ecn_pct", "mw_high"], "expression_only": ["log2_nTPM", "within_gene_pct", "within_gene_z", "gene_loss_freq"],
         "combined_expression+MW": ["log2_nTPM", "within_gene_pct", "within_gene_z", "gene_loss_freq", "mw_ecn_pct", "mw_high"]}
def model(kind): return LogisticRegression(C=0.5, class_weight="balanced", max_iter=2000) if kind == "logistic" else GradientBoostingClassifier(n_estimators=150, max_depth=2, learning_rate=0.05, subsample=0.8, random_state=0)
res, preds = [], {}
_lines = np.array(sorted(D.line.unique())); _fold = dict(zip(_lines, np.random.default_rng(19).permutation(len(_lines)) % 10))
for scheme, grp in [("leave_one_protein_out", D.gene), ("10fold_grouped_by_cell_line", D.line.map(_fold))]:
    for fs_name, fs in FEATS.items():
        for kind in ["logistic", "boosting"]:
            p = np.full(len(D), np.nan)
            for gval in grp.unique():
                te = (grp == gval).to_numpy(); tr = ~te
                if D.y[tr].nunique() < 2: continue
                sc = StandardScaler().fit(D.loc[tr, fs]); ytr = D.y[tr].to_numpy()
                kw = {"sample_weight": np.where(ytr == 1, (ytr == 0).sum() / ytr.sum(), 1.0)} if kind == "boosting" else {}
                m = model(kind).fit(sc.transform(D.loc[tr, fs]), ytr, **kw)
                p[te] = m.predict_proba(sc.transform(D.loc[te, fs]))[:, 1]
            ok = ~np.isnan(p); y = D.y.to_numpy()[ok]; pp = p[ok]; nc = D.n_claims.to_numpy()[ok]; w = np.where(nc > 0, nc, 1)
            Dk = D[ok].assign(p=pp); within = []
            for g, d in Dk.groupby("gene"):
                for _, r in d[d.y == 1].iterrows(): within.append(float((d.p > r.p).mean() + 0.5 * ((d.p == r.p).sum() - 1) / len(d)))   # mid-rank for ties
            thr = np.quantile(pp[y == 0], 0.90); sens = float((pp[y == 1] >= thr).mean()); sens_w = float(np.average(pp[y == 1] >= thr, weights=w[y == 1]))
            res.append(dict(cv=scheme, features=fs_name, model=kind, n_pos_combos=int(y.sum()), n_neg=int((y == 0).sum()), AUC=roc_auc_score(y, pp), AUPRC=average_precision_score(y, pp),
                            AUPRC_baseline=float(y.mean()), AUC_claim_weighted=roc_auc_score(y, pp, sample_weight=w), median_within_protein_rank_pct_of_positive=float(np.median(within)),
                            sensitivity_at_10pct_flag_rate=sens, claim_weighted_sensitivity_at_10pct_flag_rate=sens_w, LR_plus_at_10pct_flag_rate=sens / 0.10))
            preds[(scheme, fs_name, kind)] = p
R = pd.DataFrame(res); R.to_csv(out / "cv_performance.tsv", sep="\t", index=False)
D.assign(p_impossible_LOPO=preds[("leave_one_protein_out", "combined_expression+MW", "logistic")]).to_csv(out / "claim_level_predictions_LOPO.tsv", sep="\t", index=False)
coefs = []
for fs_name in ["combined_expression+MW", "expression_only"]:
    fs = FEATS[fs_name]; sc = StandardScaler().fit(D[fs]); m = model("logistic").fit(sc.transform(D[fs]), D.y)
    coefs.append(pd.DataFrame(dict(model=fs_name, feature=fs, standardised_coefficient=m.coef_[0])))
    if fs_name == "expression_only":
        # the deployed model uses expression only: the MW features did not improve held-out performance consistently (see cv_performance.tsv),
        # and with only 10 training proteins (8 'high') their coefficients are not estimable. Scores are class-balanced, so they are not calibrated
        # probabilities; the flag threshold is set so that 10% of unselected claims (other cell lines, full fit) are flagged.
        s_all = m.predict_proba(sc.transform(D[fs]))[:, 1]; thr = float(np.quantile(s_all[D.y.to_numpy() == 0], 0.90))
        cvr = R[(R.cv == "leave_one_protein_out") & (R.features == "expression_only") & (R.model == "logistic")].iloc[0]
        (out / "claim_plausibility_model.json").write_text(json.dumps(dict(features=fs, mean=sc.mean_.tolist(), scale=sc.scale_.tolist(), coef=m.coef_[0].tolist(), intercept=float(m.intercept_[0]),
            flag_threshold=thr, flag_rate_unselected=0.10, cv_leave_one_protein_out=dict(AUC=float(cvr.AUC), sensitivity_at_10pct=float(cvr.sensitivity_at_10pct_flag_rate), LR_plus=float(cvr.LR_plus_at_10pct_flag_rate)),
            training="25 positive (protein, cell line) combinations = 230 documented erroneous claims (S. David, preprint) vs the same 10 proteins in 1,206 other HPA cell lines; class-balanced; exploratory"), indent=1))
coef = pd.concat(coefs); coef.to_csv(out / "logistic_coefficients_full_fit.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(R.round(3).to_string()); print(coef.round(3).to_string())
