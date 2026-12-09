"""Step 28: human atlas on apparent (gel) mass instead of theoretical sequence mass.

A band on a blot is read on the gel scale, so the appropriate comparison is band position against the positions at which other proteins actually
run.  Apparent mass per human protein:
  measured  = PUMBA observed SDS-PAGE mass (Mylonas et al. 2023; PRIDE PXD026750), reproducible proteins only (>= 3 runs, log10 SD <= 0.05; step 22);
  predicted = for proteins PUMBA did not measure reproducibly, the cross-validated prediction of the migration shift from sequence: by default the model
              of step 35 (neural network on the ESM-2 protein-language-model embedding + 17 sequence/annotation features) when it
              beats the step-24 gradient boosting (17 features; 63% -> 80% within 10%) in grouped cross-validation; WB_APPARENT_PREDICTOR=gbm|neural overrides.
The released audit score (code weights 0.05*min(N,400) + 5M + 1.5S + 0.75F, 2-kDa bins, 75th/90th percentile classes) and the ECN (sigma 1 kDa) are then
recomputed on these masses, exactly as for the theoretical atlas, and compared with it.  Mass-dependent checks are repeated on the apparent scale:
the documented case proteins (13; mass-matched null), the 230 'impossible protein' claims (MW flag) and the 39 relabelling pairs measured by PUMBA.
Other species keep theoretical masses (no proteome-scale migration data exist for them).
Outputs: results/28_apparent_mass_atlas/ (Explorer data are written by 06_export_explorer_data.py)
"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "28_apparent_mass_atlas"; out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261130)

df = load_atlas("human").reset_index(drop=True); df["acc"] = df.accession.astype(str)
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[(pu.organism == "human") & (pu.n_runs >= 3) & (pu.log10_sd <= 0.05)]
obs = dict(zip(pu.accession.astype(str), pu.apparent_mw_kda_median))
# migration predictor for the apparent mass of unmeasured proteins (both prediction files are kept; WB_APPARENT_PREDICTOR=gbm|neural selects one)
import os
neural_summary = RES / "35_neural_migration_model/summary.json"   # default: the step-35 model if it beat the step-24 gradient boosting in grouped CV, otherwise step 24
neural_best = json.loads(neural_summary.read_text())["best_model"] if neural_summary.exists() else "a"
PREDICTOR = os.environ.get("WB_APPARENT_PREDICTOR", "neural" if neural_best != "a" else "gbm")
PRED_FILE = {"gbm": RES / "24_migration_classes/F_predicted_apparent_mass_human.tsv.gz", "neural": RES / "35_neural_migration_model/F_predicted_apparent_mass_human_neural.tsv.gz"}[PREDICTOR]
pr = pd.read_csv(PRED_FILE, sep="\t")
pred = dict(zip(pr.accession.astype(str), pr.pred_apparent_kda)); plo = dict(zip(pr.accession.astype(str), pr.pred_lo80_kda)); phi = dict(zip(pr.accession.astype(str), pr.pred_hi80_kda))
df["obs"] = df.acc.map(obs); df["pred"] = df.acc.map(pred)
df["apparent_kda"] = np.where(df.obs.notna(), df.obs, np.where(df.pred.notna(), df.pred, df.mw_kda))
df["apparent_source"] = np.where(df.obs.notna(), "measured (PUMBA)", np.where(df.pred.notna(), "predicted", "theoretical (no prediction)"))
assert (df.apparent_kda > 0).all()

def atlas(masses):
    d = df.drop(columns=["obs", "pred"]).copy(); d["mw_kda"] = masses
    t, _ = bin_table(d); s = score(t); c = classify(s); t = t.assign(score=s, cls=c)
    cm = dict(zip(t.bin, c)); b = np.floor(d.mw_kda / 2).astype(int); pcls = np.array([cm[x] for x in b])
    g, e = grid_landscape(d.mw_kda.to_numpy(float), 1.0, max_mw=300); pk = high_region(g, e)
    return t, pcls, (g, e), pk

tT, cT, (gT, eT), pkT = atlas(df.mw_kda.to_numpy(float))          # released (theoretical) atlas, recomputed; must reproduce the published numbers
tA, cA, (gA, eA), pkA = atlas(df.apparent_kda.to_numpy(float))    # apparent-mass atlas
assert abs(100 * np.mean(cT == "high") - 67.32) < 0.01, "theoretical atlas does not reproduce the published 67.3%"
j = tT.merge(tA, on="bin", suffixes=("_t", "_a"))
hiT, hiA = set(tT.bin[tT.cls == "high"]), set(tA.bin[tA.cls == "high"])
ecn_t = df.mw_effective_candidate_number.to_numpy(float)
ecn_a = ecn_at(df.apparent_kda.to_numpy(float), df.apparent_kda.to_numpy(float))
S = dict(apparent_predictor=PREDICTOR, n_proteins=len(df), n_measured=int((df.apparent_source == "measured (PUMBA)").sum()), n_predicted=int((df.apparent_source == "predicted").sum()),
         n_theoretical_fallback=int((df.apparent_source.str.startswith("theoretical")).sum()),
         median_apparent_over_theoretical=float(np.median(df.apparent_kda / df.mw_kda)),
         pct_apparent_within10pct_of_theoretical=100 * float(np.mean(np.abs(df.apparent_kda / df.mw_kda - 1) <= 0.10)),
         pct_proteins_high_theoretical=100 * float(np.mean(cT == "high")), pct_proteins_high_apparent=100 * float(np.mean(cA == "high")),
         pct_proteins_elevated_or_high_apparent=100 * float(np.mean(cA != "routine")),
         top_bin_theoretical=f"{tT.start[tT.score.idxmax()]:.0f}-{tT.end[tT.score.idxmax()]:.0f}", top_bin_apparent=f"{tA.start[tA.score.idxmax()]:.0f}-{tA.end[tA.score.idxmax()]:.0f}",
         max_score_theoretical=float(tT.score.max()), max_score_apparent=float(tA.score.max()),
         n_bins_theoretical=len(tT), n_bins_apparent=len(tA), n_high_bins_theoretical=len(hiT), n_high_bins_apparent=len(hiA),
         spearman_bin_scores_common_bins=float(spearmanr(j.score_t, j.score_a)[0]), n_common_bins=len(j),
         bins_changing_class_common=int((j.cls_t != j.cls_a).sum()), jaccard_high_bins=len(hiT & hiA) / len(hiT | hiA),
         protein_class_same_pct=100 * float(np.mean(cT == cA)), kappa_protein_class=float(cohen_kappa(cT, cA)),
         pct_high_to_nonhigh=100 * float(np.mean((cT == "high") & (cA != "high"))), pct_nonhigh_to_high=100 * float(np.mean((cT != "high") & (cA == "high"))),
         ecn_peak_theoretical_kda=pkT[0], ecn_region80_theoretical=f"{pkT[1]:.2f}-{pkT[2]:.2f}", ecn_peak_apparent_kda=pkA[0], ecn_region80_apparent=f"{pkA[1]:.2f}-{pkA[2]:.2f}",
         ecn_max_theoretical=pkT[3], ecn_max_apparent=pkA[3], median_ecn_theoretical=float(np.median(ecn_t)), median_ecn_apparent=float(np.median(ecn_a)),
         spearman_protein_ecn=float(spearmanr(ecn_t, ecn_a)[0]))
# the measured subset alone (no predictions involved)
mm = (df.apparent_source == "measured (PUMBA)").to_numpy()
S["measured_subset_class_same_pct"] = 100 * float(np.mean(cT[mm] == cA[mm])); S["predicted_subset_class_same_pct"] = 100 * float(np.mean(cT[~mm] == cA[~mm]))

# documented case proteins (the 13 of the manuscript), mass-matched null on the apparent scale
cases = pd.read_csv(RES / "03_negative_controls/case_proteins_paper_13_genes.tsv", sep="\t")
ci = df.index[df.acc.isin(cases.accession.astype(str))].to_numpy()
k_obs = int(np.sum(cA[ci] == "high")); lam = np.log(df.apparent_kda.to_numpy(float)); ks = []
pools = [np.where(np.abs(lam - lam[i]) <= np.log(1.10))[0] for i in ci]
for _ in range(10000): ks.append(sum(cA[rng.choice(p)] == "high" for p in pools))
ks = np.array(ks)
S.update(cases_n=len(ci), cases_high_apparent=k_obs, cases_high_theoretical=int(np.sum(cT[ci] == "high")),
         cases_null_expected_high_apparent=float(ks.mean()), cases_null_P_ge_observed_apparent=float((np.sum(ks >= k_obs) + 1) / (len(ks) + 1)))

# impossible-protein claims: MW flag on the apparent scale (definition of step 18 A1)
cl = pd.read_csv(RES / "18_editorial_simulation/A_per_protein_cell_line.tsv", sep="\t")
gcA = dict(zip(df.gene_primary.fillna("").str.upper(), cA)); gcT = dict(zip(df.gene_primary.fillna("").str.upper(), cT))
w = cl.n_claims.to_numpy(float)
sensA = float(np.sum(w * cl.gene.map(gcA).eq("high")) / w.sum()); sensT = float(np.sum(w * cl.gene.map(gcT).eq("high")) / w.sum())
S.update(impossible_claims_mw_flag_sens_theoretical=sensT, impossible_claims_mw_flag_sens_apparent=sensA,
         impossible_claims_mw_flag_LR_theoretical=sensT / np.mean(cT == "high"), impossible_claims_mw_flag_LR_apparent=sensA / np.mean(cA == "high"))

# relabelling pairs: mass difference on the apparent scale for all rows of the 99 pairs that map to human genes
pairs = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t")
dg = df.assign(g=df.gene_primary.fillna("").str.upper()).drop_duplicates("g").set_index("g")
P2 = pairs[pairs.claimed.str.upper().isin(dg.index) & pairs.source.str.upper().isin(dg.index)]
aC = P2.claimed.str.upper().map(dg.apparent_kda).to_numpy(); aS = P2.source.str.upper().map(dg.apparent_kda).to_numpy()
tC = P2.claimed.str.upper().map(dg.mw_kda).to_numpy(); tS = P2.source.str.upper().map(dg.mw_kda).to_numpy()
dT, dA = np.abs(tC - tS), np.abs(aC - aS)
S.update(pairs_n=len(P2), pairs_median_abs_delta_theoretical=float(np.median(dT)), pairs_median_abs_delta_apparent=float(np.median(dA)),
         pairs_within5kDa_theoretical_pct=100 * float((dT <= 5).mean()), pairs_within5kDa_apparent_pct=100 * float((dA <= 5).mean()),
         pairs_within10pct_theoretical_pct=100 * float((dT <= 0.1 * tC).mean()), pairs_within10pct_apparent_pct=100 * float((dA <= 0.1 * aC).mean()))

# sensitivity analysis: apparent scale calibrated to marker ladders.  PUMBA is MS-calibrated (compressed relative to marker ladders between ~30 and ~120 kDa);
# HPA capture-MS (Edfors et al. 2018, RT4/U-251, PageRuler-calibrated slices; inputs/literature/edfors2018_natcommun) gives a ladder scale for 3,258 of the
# same proteins.  Smooth increasing map log(ladder) = f(log(PUMBA)): cubic fit to binned medians (20 quantile bins), applied to every apparent mass.
ed = pd.read_csv(REV / "inputs/literature/edfors2018_natcommun/derived_capture_ms_apparent_mw_by_gene.tsv", sep="\t")
mm_ = df[df.apparent_source == "measured (PUMBA)"].assign(g=lambda x: x.gene_primary.fillna("").str.upper()).merge(ed.assign(g=ed.gene.astype(str).str.upper()), on="g")
xl, yl = np.log(mm_.apparent_kda.to_numpy(float)), np.log(mm_.capture_ms_apparent_mw_kda.to_numpy(float))
qs = np.quantile(xl, np.linspace(0, 1, 21)); xb, yb = [], []
for a, b in zip(qs[:-1], qs[1:]):
    sel = (xl >= a) & (xl <= b); xb.append(np.median(xl[sel])); yb.append(np.median(yl[sel]))
xb, yb = np.array(xb[:-1]), np.array(yb[:-1])      # top bin (> ~120 kDa) dropped: capture-MS slices are coarse there and the peak calling saturates
# smooth, strictly increasing calibration: cubic fit of the binned medians in log space; outside the fitted range the ratio is held constant
cf = np.polyfit(xb, yb, 3); f = np.poly1d(cf); grid = np.linspace(xb[0], xb[-1], 400)
assert (np.polyder(f)(grid) > 0).all(), "calibration curve is not monotone"
def to_ladder(m):
    lm = np.log(m); y = f(np.clip(lm, xb[0], xb[-1]))
    y = np.where(lm < xb[0], lm + (f(xb[0]) - xb[0]), y); y = np.where(lm > xb[-1], lm + (f(xb[-1]) - xb[-1]), y); return np.exp(y)
lad = to_ladder(df.apparent_kda.to_numpy(float)); tL, cL, (gL, eL), pkL = atlas(lad)
jl = tT.merge(tL, on="bin", suffixes=("_t", "_l"))
S.update(ladder_calibration_n_proteins=len(mm_), ladder_pct_proteins_high=100 * float(np.mean(cL == "high")),
         ladder_top_bin=f"{tL.start[tL.score.idxmax()]:.0f}-{tL.end[tL.score.idxmax()]:.0f}", ladder_ecn_peak_kda=pkL[0], ladder_ecn_region80=f"{pkL[1]:.2f}-{pkL[2]:.2f}",
         ladder_median_ecn=float(np.median(ecn_at(lad, lad))), ladder_spearman_bin_scores_vs_theoretical=float(spearmanr(jl.score_t, jl.score_l)[0]),
         ladder_protein_class_same_pct_vs_theoretical=100 * float(np.mean(cT == cL)), ladder_protein_class_same_pct_vs_apparent=100 * float(np.mean(cA == cL)),
         ladder_n_bins=len(tL))
pd.DataFrame(dict(log_pumba_bin_median=xb, log_ladder_bin_median=yb, pumba_kda=np.exp(xb), ladder_kda_binned=np.exp(yb), ladder_kda_cubic_fit=np.exp(f(xb)))).to_csv(out / "ladder_calibration_map.tsv", sep="\t", index=False)
df["apparent_ladder_kda"] = lad

# outputs
pd.DataFrame([S]).T.rename(columns={0: "value"}).to_csv(out / "summary.tsv", sep="\t")
df.assign(class_theoretical_atlas=cT, class_apparent_atlas=cA, ecn_apparent=ecn_a, pred_lo80_kda=df.acc.map(plo), pred_hi80_kda=df.acc.map(phi))[
    ["accession", "gene_primary", "mw_kda", "apparent_kda", "apparent_source", "obs", "pred", "pred_lo80_kda", "pred_hi80_kda", "class_theoretical_atlas",
     "class_apparent_atlas", "mw_effective_candidate_number", "ecn_apparent", "apparent_ladder_kda"]].rename(columns={"obs": "observed_pumba_kda", "pred": "predicted_apparent_kda"}).to_csv(
    out / "apparent_mass_human.tsv.gz", sep="\t", index=False)
tA.to_csv(out / "bin_table_apparent.tsv", sep="\t", index=False)
top = lambda t: t.sort_values("score", ascending=False).head(10)[["start", "end", "N", "M", "S", "F", "score", "cls"]].reset_index(drop=True)
pd.concat([top(tT).add_suffix("_theoretical"), top(tA).add_suffix("_apparent")], axis=1).to_csv(out / "top10_bins_theoretical_vs_apparent.tsv", sep="\t", index=False)
pd.DataFrame(dict(mw_kda=gA, ecn_apparent=eA, ecn_theoretical=eT)).to_csv(out / "ecn_landscape_apparent_vs_theoretical.tsv", sep="\t", index=False)
pd.crosstab(pd.Series(cT, name="class_theoretical"), pd.Series(cA, name="class_apparent")).to_csv(out / "protein_class_crosstab.tsv", sep="\t")
(out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
for k, v in S.items(): print(f"{k}: {v}")
print(pd.read_csv(out / "top10_bins_theoretical_vs_apparent.tsv", sep="\t").to_string())
