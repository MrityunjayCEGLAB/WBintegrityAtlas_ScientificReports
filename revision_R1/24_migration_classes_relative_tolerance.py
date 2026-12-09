"""Step 24: migration deviation by protein class, proportional mass tolerance, cross-species divergence and a publication-matched control.
 A. PUMBA migration deviation D = 100*(observed - theoretical)/theoretical: thresholds 5/10/20/30% overall and by protein class
    (signal peptide, glycosylated, propeptide, transit peptide, lipidated, single-/multi-pass membrane, secreted; sequence-derived:
    hydrophobicity (GRAVY), acidic proteins (pI), disorder-promoting composition).
 B. Prediction of the deviation for proteins that PUMBA did not measure: ridge and gradient-boosting regression of log2(observed/theoretical)
    on sequence/annotation features, 5-fold cross-validation grouped by gene-symbol stem (homologues kept together).
 C. Proportional (log-scale) mass tolerance: effective candidate number with Gaussian weights on ln(MW) (sigma = 2, 3, 5% of the mass), compared with the
    fixed sigma = 1 kDa ECN, on the proteome landscape, on YCharOS knockout outcomes (same-size wrong bands) and on priority classes.
 D. Cross-species comparison of normalised mass distributions (Jensen-Shannon divergence, Wasserstein distance; full reference proteome,
    Swiss-Prot only and orthologue-matched), with sampling-noise floors from random draws.
 E. Negative control N6: case proteins versus random proteins matched on research attention (number of PubMed articles, NCBI gene2pubmed decile).
 F. Predicted apparent mass for every human protein (gradient-boosting model of B), with an 80% interval from the cross-validated residuals.
Outputs: results/24_migration_classes/
"""
import sys, json, re, warnings; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
warnings.filterwarnings("ignore")
from wbr_engine import *
from wbr_pipeline import fasta_flags
from scipy.stats import spearmanr, mannwhitneyu
from scipy.spatial.distance import jensenshannon
from scipy.stats import wasserstein_distance
out = RES / "24_migration_classes"; out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261129)
RESULT = {}

# atlas, PUMBA apparent masses, UniProt features and sequences
df = load_atlas("human").reset_index(drop=True); df["acc"] = df.accession.astype(str); df["g"] = df.gene_primary.fillna("").str.upper()
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[pu.organism == "human"]
ft = pd.read_csv(REV / "inputs/human_uniprot_features.tsv", sep="\t", dtype=str).fillna("")
seqs = {}
import gzip
acc = None
with gzip.open(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz", "rt") as fh:
    for line in fh:
        if line.startswith(">"): acc = line.split("|")[1]; seqs[acc] = []
        else: seqs[acc].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
from Bio.SeqUtils.ProtParam import ProteinAnalysis
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
def seqfeat(s):
    s = "".join(c for c in s if c in KD); n = max(len(s), 1)
    try: pi = ProteinAnalysis(s).isoelectric_point()
    except Exception: pi = np.nan
    f = lambda cs: sum(s.count(c) for c in cs) / n
    return dict(gravy=sum(KD[c] for c in s) / n, pI=pi, frac_acidic=f("DE"), frac_basic=f("KR"), frac_P=f("P"), frac_disorder_promoting=f("ARGQSPEK"),
                frac_aromatic=f("FWY"), frac_C=f("C"))

m = df.merge(pu[["accession", "apparent_mw_kda_median", "log10_sd", "n_runs"]], left_on="acc", right_on="accession", how="left")
good = m.apparent_mw_kda_median.notna() & (m.n_runs >= 3) & (m.log10_sd <= 0.05)
P = m[good].copy(); P["obs"] = P.apparent_mw_kda_median; P["D"] = 100 * (P.obs - P.mw_kda) / P.mw_kda; P["l2r"] = np.log2(P.obs / P.mw_kda)
P = P.merge(ft, left_on="acc", right_on="Entry", how="left")
SF = pd.DataFrame([seqfeat(seqs.get(a, "")) for a in P.acc]); P = pd.concat([P.reset_index(drop=True), SF], axis=1)
loc = P["Subcellular location [CC]"].fillna("")
P["n_glyco"] = P.Glycosylation.fillna("").str.count("CARBOHYD")
CLASSES = {
 "signal peptide": P["Signal peptide"].fillna("") != "",
 "glycosylated (UniProt)": P.n_glyco > 0,
 "propeptide": P.Propeptide.fillna("") != "",
 "transit peptide": P["Transit peptide"].fillna("") != "",
 "lipidated": P.Lipidation.fillna("") != "",
 "single-pass membrane": loc.str.contains("Single-pass", case=False),
 "multi-pass membrane": loc.str.contains("Multi-pass", case=False),
 "secreted": loc.str.contains("Secreted", case=False),
 "hydrophobic (GRAVY top 10%)": P.gravy >= P.gravy.quantile(0.9),
 "acidic (pI < 5)": P.pI < 5,
 "disorder-promoting composition (top 10%)": P.frac_disorder_promoting >= P.frac_disorder_promoting.quantile(0.9),
 "none of the above": None,
}
anyc = np.zeros(len(P), bool)
for k, v in CLASSES.items():
    if v is not None: anyc |= v.to_numpy()
CLASSES["none of the above"] = pd.Series(~anyc)
def dstats(sub, name):
    D = sub.D; a = D.abs()
    return dict(group=name, n=len(sub), median_ratio=float((sub.obs / sub.mw_kda).median()), median_D_pct=float(D.median()),
                pct_absD_gt5=100 * float((a > 5).mean()), pct_absD_gt10=100 * float((a > 10).mean()), pct_absD_gt20=100 * float((a > 20).mean()),
                pct_absD_gt30=100 * float((a > 30).mean()), pct_heavier_gt10=100 * float((D > 10).mean()), pct_lighter_gt10=100 * float((D < -10).mean()))
rows = [dstats(P, "all reproducible PUMBA proteins")]
for k, v in CLASSES.items():
    v = v.to_numpy(); r = dstats(P[v], k); r["P_absD_vs_rest"] = float(mannwhitneyu(P.D.abs()[v], P.D.abs()[~v]).pvalue) if v.sum() > 5 and (~v).sum() > 5 else np.nan; rows.append(r)
A = pd.DataFrame(rows); A.to_csv(out / "A_migration_deviation_by_class.tsv", sep="\t", index=False)
RESULT["A"] = {r["group"]: r for r in rows}
# proteins with the largest deviation in either direction
P.sort_values("D")[["g", "acc", "mw_kda", "obs", "D", "n_runs"]].head(25).to_csv(out / "A_fastest_relative_to_theoretical.tsv", sep="\t", index=False)
P.sort_values("D", ascending=False)[["g", "acc", "mw_kda", "obs", "D", "n_runs"]].head(25).to_csv(out / "A_slowest_relative_to_theoretical.tsv", sep="\t", index=False)

# B. prediction of the deviation
from sklearn.linear_model import RidgeCV
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.model_selection import GroupKFold
FEAT = ["logmw", "gravy", "pI", "frac_acidic", "frac_basic", "frac_P", "frac_disorder_promoting", "frac_aromatic", "frac_C", "sig", "n_glyco", "prop", "transit", "lipid", "single", "multi", "secreted"]
X = pd.DataFrame(dict(logmw=np.log(P.mw_kda), gravy=P.gravy, pI=P.pI.fillna(P.pI.median()), frac_acidic=P.frac_acidic, frac_basic=P.frac_basic, frac_P=P.frac_P,
                      frac_disorder_promoting=P.frac_disorder_promoting, frac_aromatic=P.frac_aromatic, frac_C=P.frac_C, sig=CLASSES["signal peptide"].astype(float).to_numpy(),
                      n_glyco=np.log1p(P.n_glyco), prop=CLASSES["propeptide"].astype(float).to_numpy(), transit=CLASSES["transit peptide"].astype(float).to_numpy(),
                      lipid=CLASSES["lipidated"].astype(float).to_numpy(), single=CLASSES["single-pass membrane"].astype(float).to_numpy(),
                      multi=CLASSES["multi-pass membrane"].astype(float).to_numpy(), secreted=CLASSES["secreted"].astype(float).to_numpy()))[FEAT].to_numpy(float)
y = P.l2r.to_numpy(float); groups = P.g.str.extract(r"^([A-Z]+)")[0].fillna(P.acc).to_numpy()
pred = {"ridge": np.zeros(len(y)), "gbm": np.zeros(len(y))}
for tr, te in GroupKFold(5).split(X, y, groups):
    mu, sd = X[tr].mean(0), X[tr].std(0) + 1e-9
    pred["ridge"][te] = RidgeCV(alphas=np.logspace(-3, 3, 13)).fit((X[tr] - mu) / sd, y[tr]).predict((X[te] - mu) / sd)
    pred["gbm"][te] = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X[tr], y[tr]).predict(X[te])
B = []
obs = P.obs.to_numpy(); th = P.mw_kda.to_numpy()
for k, p in pred.items():
    r2 = 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2); adj = th * 2 ** p
    big = np.abs(P.D.to_numpy()) > 20
    B.append(dict(model=k, cv="5-fold grouped by gene-symbol stem", n=len(y), R2=float(r2), spearman=float(spearmanr(y, p)[0]),
                  pct_within10_theoretical=100 * float(np.mean(np.abs(obs / th - 1) <= 0.10)), pct_within10_predicted=100 * float(np.mean(np.abs(obs / adj - 1) <= 0.10)),
                  pct_within20_theoretical=100 * float(np.mean(np.abs(obs / th - 1) <= 0.20)), pct_within20_predicted=100 * float(np.mean(np.abs(obs / adj - 1) <= 0.20)),
                  n_absD_gt20=int(big.sum()), pct_direction_correct_absD_gt20=100 * float(np.mean(np.sign(p[big]) == np.sign(y[big]))),
                  pct_absD_gt20_brought_within20=100 * float(np.mean(np.abs(obs[big] / adj[big] - 1) <= 0.20))))
B = pd.DataFrame(B); B.to_csv(out / "B_deviation_prediction_cv.tsv", sep="\t", index=False); RESULT["B"] = B.set_index("model").to_dict("index")
full = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X, y)
mu, sd = X.mean(0), X.std(0) + 1e-9; rid = RidgeCV(alphas=np.logspace(-3, 3, 13)).fit((X - mu) / sd, y)
pd.DataFrame(dict(feature=FEAT, ridge_coef_standardised=rid.coef_)).to_csv(out / "B_ridge_coefficients.tsv", sep="\t", index=False)
P.assign(pred_l2r_ridge_cv=pred["ridge"], pred_l2r_gbm_cv=pred["gbm"])[["g", "acc", "mw_kda", "obs", "D", "l2r", "pred_l2r_ridge_cv", "pred_l2r_gbm_cv"]].to_csv(out / "B_predictions_cv.tsv", sep="\t", index=False)

# C. ECN with a proportional mass tolerance
mw = df.mw_kda.to_numpy(float); lmw = np.log(mw)
ecn_fixed = df.mw_effective_candidate_number.to_numpy(float)
C = []; ecn_rel = {}
g = np.arange(5, 300.25, 0.25)
_, e_fixed_grid = grid_landscape(mw, 1.0, max_mw=300.0); gf = np.arange(0, 300.25, 0.25)
land = pd.DataFrame(dict(mw_kda=gf, ecn_fixed_sigma1kDa=e_fixed_grid))
for s in (0.02, 0.03, 0.05):
    e = ecn_at(lmw, lmw, s); ecn_rel[s] = e
    eg = ecn_at(np.log(np.maximum(gf, 0.5)), lmw, s); land[f"ecn_rel_sigma{int(s * 100)}pct"] = eg
    msk = (gf >= 3) & (gf <= 200); ipk = np.argmax(np.where(msk, eg, -1))
    pct = pd.Series(e).rank(pct=True).to_numpy(); cls_rel = np.where(pct >= 0.90, "high", np.where(pct >= 0.75, "elevated", "routine"))
    cls_rel_bin = None
    C.append(dict(sigma_relative=s, spearman_vs_fixed_ecn=float(spearmanr(e, ecn_fixed)[0]), median_ecn=float(np.median(e)), median_ecn_pct_proteome=100 * float(np.median(e)) / len(mw),
                  peak_kda=float(gf[ipk]), median_ecn_fixed=float(np.median(ecn_fixed))))
land.to_csv(out / "C_landscapes_fixed_vs_relative.tsv", sep="\t", index=False)
# overlap of the top-ranked proteins (P75 and P90) under the fixed and the relative ECN
for row in C:
    s = row["sigma_relative"]; e = ecn_rel[s]
    for q in (0.75, 0.90):
        a = set(np.where(ecn_fixed >= np.quantile(ecn_fixed, q))[0]); b = set(np.where(e >= np.quantile(e, q))[0])
        row[f"jaccard_top{int(100 - 100 * q)}pct_vs_fixed"] = len(a & b) / len(a | b)
# YCharOS: same-size wrong-band rate per target against the ECN at the predicted mass
T = pd.read_csv(RES / "23_ycharos/target_level.tsv", sep="\t")
for row in C:
    s = row["sigma_relative"]; et = ecn_at(np.log(T.pred.to_numpy(float)), lmw, s)
    r = spearmanr(et, T.rate_near10); row["ycharos_spearman_rate_near10"] = float(r[0]); row["ycharos_P"] = float(r[1]); row["ycharos_n_targets"] = len(T)
rf = spearmanr(T.ecn, T.rate_near10); rw = spearmanr(T.n10, T.rate_near10)
RESULT["C_ycharos_fixed"] = dict(spearman=float(rf[0]), P=float(rf[1])); RESULT["C_ycharos_window10"] = dict(spearman=float(rw[0]), P=float(rw[1]))
Cdf = pd.DataFrame(C); Cdf.to_csv(out / "C_relative_tolerance_ecn.tsv", sep="\t", index=False); RESULT["C"] = Cdf.set_index("sigma_relative").to_dict("index")
pd.DataFrame(dict(accession=df.accession, gene=df.gene_primary, mw_kda=mw, ecn_fixed_sigma1kDa=ecn_fixed, ecn_rel_sigma3pct=ecn_rel[0.03],
                  ecn_rel_sigma3pct_pct_proteome=100 * ecn_rel[0.03] / len(mw))).to_csv(out / "C_protein_level_relative_ecn_human.tsv.gz", sep="\t", index=False)

# D. divergence of mass distributions between species
def masses(sp, reviewed_only=False):
    d = load_atlas(sp)
    if reviewed_only:
        fl = fasta_flags(SPECIES[sp]["fasta"]); d = d[d.accession.map(fl) == "sp"]
    return d.mw_kda.to_numpy(float), d
edges = np.arange(0, 302, 2.0)
def dens(x): h, _ = np.histogram(np.clip(x, 0, 299.99), edges); return h / h.sum()
def lddens(x):
    e = np.linspace(np.log(3), np.log(300), 121); h, _ = np.histogram(np.log(np.clip(x, 3.01, 299.9)), e); return h / h.sum()
D = []
for subset in ("full reference proteome", "Swiss-Prot only"):
    hm, _ = masses("human", subset != "full reference proteome")
    for sp in ["mouse", "chicken", "cow", "fruitfly", "yeast"]:
        om, _ = masses(sp, subset != "full reference proteome")
        js = jensenshannon(dens(hm), dens(om), base=2) ** 2; jsl = jensenshannon(lddens(hm), lddens(om), base=2) ** 2
        wd = wasserstein_distance(np.clip(hm, 0, 300), np.clip(om, 0, 300))
        # sampling-noise floor for these sample sizes: JS between two random draws of the pooled masses of the same sizes
        pool = np.concatenate([hm, om]); nf = [jensenshannon(dens(rng.choice(pool, len(hm))), dens(rng.choice(pool, len(om))), base=2) ** 2 for _ in range(200)]
        D.append(dict(subset=subset, species=sp, n_human=len(hm), n_other=len(om), JS_divergence_2kDa=float(js), JS_noise_floor_median=float(np.median(nf)),
                      JS_noise_floor_95pct=float(np.percentile(nf, 95)), JS_divergence_logscale=float(jsl), wasserstein_kDa=float(wd),
                      median_mw_human=float(np.median(hm)), median_mw_other=float(np.median(om))))
# orthologue-matched (same gene symbol, Swiss-Prot both sides)
_, H = masses("human", True); H = H.assign(g=H.gene_primary.fillna("").str.upper()); H = H[H.g != ""].drop_duplicates("g")
for sp in ["mouse", "chicken", "cow", "fruitfly", "yeast"]:
    _, O = masses(sp, True); O = O.assign(g=O.gene_primary.fillna("").str.upper()); O = O[O.g != ""].drop_duplicates("g")
    mm = H.merge(O, on="g", suffixes=("_h", "_o"))
    if len(mm) < 30: continue
    js = jensenshannon(dens(mm.mw_kda_h.to_numpy()), dens(mm.mw_kda_o.to_numpy()), base=2) ** 2
    D.append(dict(subset="orthologue-matched (same gene symbol, Swiss-Prot)", species=sp, n_human=len(mm), n_other=len(mm), JS_divergence_2kDa=float(js),
                  wasserstein_kDa=float(wasserstein_distance(np.clip(mm.mw_kda_h, 0, 300), np.clip(mm.mw_kda_o, 0, 300))),
                  median_mw_human=float(mm.mw_kda_h.median()), median_mw_other=float(mm.mw_kda_o.median())))
# noise floor within human: a random half of the proteome against the other half
half = rng.choice(len(masses("human")[0]), len(masses("human")[0]) // 2, replace=False); hm_all = masses("human")[0]
D.append(dict(subset="noise floor", species="human random half vs other half", JS_divergence_2kDa=float(jensenshannon(dens(hm_all[half]), dens(np.delete(hm_all, half)), base=2) ** 2)))
Ddf = pd.DataFrame(D); Ddf.to_csv(out / "D_cross_species_divergence.tsv", sep="\t", index=False); RESULT["D"] = Ddf.to_dict("records")

# E. negative control matched on publication count
gf_ = pd.read_csv(RES / "16_source_ranking/gene_features_human.tsv", sep="\t")
cls_map = dict(zip(df.accession, df.audit_priority.astype(str).str.lower()))
gf_["high"] = gf_.accession.map(cls_map).str.startswith("high")
gf_["dec"] = pd.qcut(gf_.log_publications.rank(method="first"), 10, labels=False)
E = []
for name, f in [("paper_13_genes", "case_proteins_paper_13_genes.tsv"), ("code_10_genes", "case_proteins_code_10_genes.tsv")]:
    cs = pd.read_csv(RES / "03_negative_controls" / f, sep="\t"); col = [c for c in cs.columns if c.lower() in ("accession", "acc")][0]
    cg = gf_[gf_.accession.isin(cs[col])]; n = len(cg); k_obs = int(cg.high.sum())
    for label, pool_mask in [("N6_publication_decile_matched", np.ones(len(gf_), bool)), ("N6b_publication_decile_matched_20_80kDa", ((gf_.mw_kda >= 20) & (gf_.mw_kda <= 80)).to_numpy())]:
        pools = {d: np.where((gf_.dec == d).to_numpy() & pool_mask)[0] for d in range(10)}
        ks = np.array([sum(gf_.high.iloc[rng.choice(pools[d])] for d in cg.dec) for _ in range(20000)])
        E.append(dict(case_set=name, null=label, n_case=n, observed_in_high=k_obs, expected_in_high=float(ks.mean()), P_null_ge_observed=float((np.sum(ks >= k_obs) + 1) / (len(ks) + 1)),
                      median_publications_cases=float(np.expm1(cg.log_publications).median()), case_publication_deciles=",".join(map(str, sorted(cg.dec.tolist())))))
Edf = pd.DataFrame(E); Edf.to_csv(out / "E_publication_matched_null.tsv", sep="\t", index=False); RESULT["E"] = Edf.to_dict("records")

# F. predicted apparent mass for every human protein (shown in the Explorer as a prediction)
SFa = pd.DataFrame([seqfeat(seqs.get(a, "")) for a in df.acc]); FA = df[["acc"]].merge(ft, left_on="acc", right_on="Entry", how="left").fillna("")
la = FA["Subcellular location [CC]"]
XA = pd.DataFrame(dict(logmw=np.log(df.mw_kda), gravy=SFa.gravy, pI=SFa.pI.fillna(P.pI.median()), frac_acidic=SFa.frac_acidic, frac_basic=SFa.frac_basic, frac_P=SFa.frac_P,
                       frac_disorder_promoting=SFa.frac_disorder_promoting, frac_aromatic=SFa.frac_aromatic, frac_C=SFa.frac_C, sig=(FA["Signal peptide"] != "").astype(float),
                       n_glyco=np.log1p(FA.Glycosylation.str.count("CARBOHYD")), prop=(FA.Propeptide != "").astype(float), transit=(FA["Transit peptide"] != "").astype(float),
                       lipid=(FA.Lipidation != "").astype(float), single=la.str.contains("Single-pass", case=False).astype(float), multi=la.str.contains("Multi-pass", case=False).astype(float),
                       secreted=la.str.contains("Secreted", case=False).astype(float)))[FEAT].to_numpy(float)
pa = full.predict(XA); res_cv = y - pred["gbm"]; lo, hi = np.percentile(res_cv, [10, 90])
Fdf = pd.DataFrame(dict(accession=df.accession, gene=df.gene_primary, mw_kda=df.mw_kda, pred_apparent_kda=df.mw_kda * 2 ** pa, pred_lo80_kda=df.mw_kda * 2 ** (pa + lo),
                        pred_hi80_kda=df.mw_kda * 2 ** (pa + hi), measured_in_pumba=df.acc.isin(P.acc)))
Fdf.to_csv(out / "F_predicted_apparent_mass_human.tsv.gz", sep="\t", index=False)
RESULT["F"] = dict(n=len(Fdf), residual_log2_p10=float(lo), residual_log2_p90=float(hi), coverage80_cv=float(np.mean((res_cv >= lo) & (res_cv <= hi))))
(out / "results.json").write_text(json.dumps(RESULT, indent=1, default=float))
pd.set_option("display.width", 250)
print(A.round(2).to_string()); print(B.round(3).T.to_string()); print(Cdf.round(3).T.to_string()); print(RESULT["C_ycharos_fixed"], RESULT["C_ycharos_window10"])
print(Ddf.round(4).to_string()); print(Edf.to_string())
