"""Step 16: rank the candidate sources Y of a relabelled band, given the claimed protein X.

Training/evaluation data: documented relabelling pairs from public sources (ORI, journal correction/retraction notices; inputs/public_cases).
Model: L2-logistic regression (and gradient boosting as comparator) on candidate-level features; leave-one-source-document-out cross-validation.
Features of candidate Y relative to X: log(|dMW|+0.1), same-class window indicator (|dMW|<=2), Y is a common marker, log mean tissue expression of Y (HPA), Y signalling-tag, Y family-tag, ECN percentile of Y, shared gene-symbol prefix (paralog proxy).
Evaluation: rank of the true source among ALL ~20k proteins (percentile; 0 = best), recall@1%/5%, vs baselines (|dMW| only; marker only; random).
Outputs: results/16_source_ranking/"""
import sys, zipfile; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import GradientBoostingClassifier
from sklearn.preprocessing import StandardScaler
import warnings; warnings.filterwarnings("ignore")
out = RES / "16_source_ranking"; out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(16)
P = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t")
# curated pairs with known direction (label_corrected + source_image_label), one row per unique claimed->source pair
P = P[P.evidence_class.isin(["label_corrected", "source_image_label"])].drop_duplicates(["claimed", "source"]).reset_index(drop=True)
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper(); df = df.drop_duplicates("g").reset_index(drop=True); gidx = {g: i for i, g in enumerate(df.g)}
mw = df.mw_kda.to_numpy(float); is_m = df.is_marker.astype(str).str.lower().eq("true").to_numpy(float); is_s = df.is_signaling_prefix.astype(str).str.lower().eq("true").to_numpy(float); is_f = (df.families.fillna("") != "").to_numpy(float)
ecnp = df.mw_effective_candidate_number.rank(pct=True).to_numpy()
with zipfile.ZipFile(REV / "inputs/hpa_rna_tissue_consensus.tsv.zip") as z: t = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
expr = t.assign(g=t["Gene name"].str.upper()).groupby("g").nTPM.mean(); lexp = np.log1p(df.g.map(expr).fillna(0).to_numpy())
pref = df.g.str.extract(r"^([A-Z]+)")[0].fillna("").to_numpy()
# research-attention prior = log(1 + number of PubMed articles linked to the gene) (NCBI gene2pubmed, human; public domain)
g2p = REV / "inputs/ncbi_gene/gene2pubmed.gz"
if g2p.exists():
    gp = pd.read_csv(g2p, sep="\t", usecols=[0, 1], names=["tax", "GeneID"], header=0, dtype={"tax": int, "GeneID": int}); gp = gp[gp.tax == 9606].GeneID.value_counts()
    gi = pd.read_csv(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"]); sym2n = dict(zip(gi.Symbol.str.upper(), gi.GeneID.map(gp).fillna(0)))
    lpub = np.log1p(df.g.map(sym2n).fillna(0).to_numpy(float))
else: lpub = np.zeros(len(df))
FS = list(range(9))                 # indices of the features in use; changed in place for each feature set
def feats(ix, iy):
    """Feature matrix of candidates iy relative to the claimed protein ix (columns selected by FS)."""
    d = np.abs(mw[iy] - mw[ix]); return np.column_stack([np.log(d + 0.1), (d <= 2).astype(float), is_m[iy], lexp[iy], is_s[iy], is_f[iy], ecnp[iy], (pref[iy] == pref[ix]).astype(float), lpub[iy]])[:, FS]
NAMES_ALL = ["log_abs_dMW", "within_2kDa", "Y_is_marker", "log_expression_Y", "Y_signalling", "Y_family_tag", "Y_ECN_percentile", "shared_symbol_prefix", "log_publications_Y"]
names = NAMES_ALL
P["ix"] = P.claimed.map(gidx); P["iy"] = P.source.map(gidx); P["grp"] = P.document_id
allidx = np.arange(len(df))
def fit(train_rows, kind):
    """Fit on the documented sources (positives) and 400 random proteins per pair (negatives); returns scaler and model."""
    X, y = [], []
    for _, r in train_rows.iterrows():
        neg = rng.choice(allidx[(allidx != r.iy) & (allidx != r.ix)], 400, replace=False); idx = np.r_[r.iy, neg]; X.append(feats(r.ix, idx)); y += [1] + [0] * 400
    X = np.vstack(X); y = np.array(y); sc = StandardScaler().fit(X)
    m = LogisticRegression(C=0.3, class_weight="balanced", max_iter=1000) if kind == "logistic" else GradientBoostingClassifier(n_estimators=80, max_depth=2, learning_rate=0.08, subsample=0.8, random_state=0)
    return sc, m.fit(sc.transform(X), y)
import sys as _s
SETS = {"A_mass_only": [0, 1], "B_mass+marker": [0, 1, 2], "C_mass+marker+expression": [0, 1, 2, 3], "D_mass+marker+expression+prefix": [0, 1, 2, 3, 7], "E_all_8": list(range(8)), "F_all_9_with_publications": list(range(9)), "G_publications_only": [8], "H_mass+publications": [0, 1, 8], "I_mass+marker+publications": [0, 1, 2, 8]}
import os
res = []
for setname, fs in (SETS.items() if not os.environ.get("WBR_SKIP_CV") else []):
    FS[:] = fs
    for _, r in P.iterrows():
        tr = P[P.grp != r.grp]; sc, m = fit(tr, "logistic"); cand = allidx[allidx != r.ix]; s_ = m.decision_function(sc.transform(feats(r.ix, cand)))
        true = s_[np.where(cand == r.iy)[0][0]]; rank = (s_ > true).sum(); res.append(dict(model="logistic_" + setname, case_id=r.case_id, claimed=r.claimed, source=r.source, rank=int(rank + 1), rank_pct=rank / len(cand), n_candidates=len(cand)))
for nm, sc_fn in [("baseline_abs_dMW_only", lambda ix, cand: -np.abs(mw[cand] - mw[ix])), ("baseline_marker_only", lambda ix, cand: is_m[cand] + 1e-6 * rng.random(len(cand)))]:
    for _, r in P.iterrows():
        cand = allidx[allidx != r.ix]; s_ = sc_fn(r.ix, cand); true = s_[np.where(cand == r.iy)[0][0]]; rank = (s_ > true).sum(); res.append(dict(model=nm, case_id=r.case_id, claimed=r.claimed, source=r.source, rank=int(rank + 1), rank_pct=rank / len(cand), n_candidates=len(cand)))
R = pd.DataFrame(res)
if len(R): R.to_csv(out / "per_pair_rank_leave_one_document_out.tsv", sep="\t", index=False)
if len(R):
  S = R.groupby("model").agg(n_pairs=("rank", "size"), median_rank=("rank", "median"), median_rank_pct=("rank_pct", "median"), recall_top_0_1pct=("rank_pct", lambda x: (x <= 0.001).mean()), recall_top_1pct=("rank_pct", lambda x: (x <= 0.01).mean()), recall_top_5pct=("rank_pct", lambda x: (x <= 0.05).mean()), recall_top_33_proteins=("rank", lambda x: (x <= 33).mean())).reset_index()
  S.loc[len(S)] = dict(model="random_expectation", n_pairs=len(P), median_rank=len(df) / 2, median_rank_pct=0.5, recall_top_0_1pct=0.001, recall_top_1pct=0.01, recall_top_5pct=0.05, recall_top_33_proteins=33 / len(df))
  S.to_csv(out / "model_summary.tsv", sep="\t", index=False)
FS[:] = SETS["F_all_9_with_publications"]; names = [NAMES_ALL[i] for i in FS]
sc, m = fit(P, "logistic")
import json
(out / "source_ranking_model.json").write_text(json.dumps(dict(features=names, mean=sc.mean_.tolist(), scale=sc.scale_.tolist(), coef=m.coef_[0].tolist(), intercept=float(m.intercept_[0]), n_pairs=len(P), note="L2-logistic regression fitted on all documented pairs; exploratory"), indent=1))
pd.DataFrame(dict(gene=df.g, accession=df.accession, protein_name=df.protein_name, mw_kda=df.mw_kda, is_marker=is_m, is_signalling=is_s, is_family=is_f, log_expression=lexp, ecn_percentile=ecnp, log_publications=lpub)).to_csv(out / "gene_features_human.tsv", sep="\t", index=False)
pd.DataFrame(dict(feature=names, standardised_coefficient=m.coef_[0])).to_csv(out / "logistic_coefficients_full_fit.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); print(S.round(4).to_string()); print(pd.DataFrame(dict(feature=names, coef=m.coef_[0])).round(3).to_string())
