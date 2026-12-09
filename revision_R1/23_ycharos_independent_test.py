"""Step 23: independent experimental test with knockout-validated antibodies.

Data: YCharOS (Ayoubi et al. 2023 eLife 12:RP91645, CC BY 4.0): commercial antibodies tested by western blot on parental vs isogenic knockout lysates.
Per-antibody band positions were read from the published WB figures (AI-assisted visual curation; inputs/ycharos/README.md). A band present in both
parental and KO lanes is, by construction, not the target protein ('KO-persistent band'), and so serves as ground truth for 'a band that is another protein'.
Questions (eLife-2023 set, 65 targets; antibodies with a WB panel):
 Q1 How often does an antibody give a KO-persistent band near the target's expected size (within +-10% / +-5 kDa of the predicted MW)?
 Q2 Are KO-persistent bands enriched near the target's own predicted mass (vs the predicted mass of a random other target; permutation)?
 Q3 Does molecular-weight crowding at the target mass (atlas ECN / audit class) predict such same-size wrong bands? (per target, Spearman; per antibody,
    logistic with target-cluster bootstrap).
Outputs: results/23_ycharos/"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr, mannwhitneyu
from sklearn.linear_model import LogisticRegression
out = RES / "23_ycharos"; out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(23)
Y = pd.read_csv(REV / "inputs/ycharos/ycharos_wb_antibodies.tsv", sep="\t", dtype=str).fillna("")
Y = Y[(Y.in_elife2023.str.lower() == "yes") & (~Y.wb_outcome.str.startswith("not tested")) & (Y.predicted_mw_kda != "")].copy().reset_index(drop=True)
Y["pred"] = Y.predicted_mw_kda.astype(float)
def ko_persistent(detail):
    """Masses (kDa) of the bands marked 'both' (parental and KO) in an other_bands_detail string 'mass:status;...'."""
    o = []
    for tok in detail.split(";"):
        if ":" in tok:
            mstr, st = tok.split(":", 1)
            try:
                if st.strip() == "both": o.append(float(mstr.strip().lstrip("~")))
            except ValueError: pass
    return o
Y["kop"] = Y.other_bands_detail.map(ko_persistent)
def near(bands, pred, rel=0.10, absd=None): return any((abs(b - pred) <= (absd if absd else rel * pred)) for b in bands)
Y["kop_near10"] = [near(b, p) for b, p in zip(Y.kop, Y.pred)]; Y["kop_near5k"] = [near(b, p, absd=5) for b, p in zip(Y.kop, Y.pred)]; Y["kop_near20"] = [near(b, p, rel=0.20) for b, p in zip(Y.kop, Y.pred)]
atlas = load_atlas("human"); mw = atlas.mw_kda.to_numpy(float); t, _ = bin_table(atlas); s = score(t); c = classify(s); cmap = dict(zip(t.bin, c))
Y["ecn_at_pred"] = ecn_at(Y.pred.to_numpy(float), mw); Y["class_at_pred"] = [cmap.get(int(np.floor(x / 2)), "routine") for x in Y.pred]
Y["n_within_10pct"] = [int((np.abs(mw - p) <= 0.1 * p).sum()) for p in Y.pred]
res = dict(n_antibodies=len(Y), n_targets=int(Y.target_gene.nunique()), outcome_counts=Y.wb_outcome.value_counts().to_dict(),
           pct_with_any_ko_persistent_band=100 * float((Y.kop.map(len) > 0).mean()),
           pct_ko_persistent_within_10pct=100 * float(Y.kop_near10.mean()), pct_ko_persistent_within_5kDa=100 * float(Y.kop_near5k.mean()), pct_ko_persistent_within_20pct=100 * float(Y.kop_near20.mean()))
for oc, d in Y.groupby("wb_outcome"): res[f"pct_within_10pct__{oc}"] = 100 * float(d.kop_near10.mean()); res[f"n__{oc}"] = len(d)
bi = np.array([i for i, bl in enumerate(Y.kop) for _ in bl]); bm = np.array([b for bl in Y.kop for b in bl]); preds = Y.pred.to_numpy(); tg = Y.target_gene.to_numpy()
obs = float(np.mean(np.abs(bm - preds[bi]) <= 0.10 * preds[bi])); tpred = Y.groupby("target_gene").pred.first(); tl, tv = tpred.index.to_numpy(), tpred.to_numpy(); null = []
for _ in range(5000):
    perm = dict(zip(tl, rng.permutation(tv))); pp = np.array([perm[tg[i]] for i in bi]); null.append(np.mean(np.abs(bm - pp) <= 0.10 * pp))
null = np.array(null); res.update(n_ko_persistent_bands=int(len(bm)), frac_bands_within_10pct_own_target=obs, frac_bands_within_10pct_permuted_targets=float(null.mean()),
                                  enrichment_ratio=obs / float(null.mean()), P_enrichment=float((np.sum(null >= obs) + 1) / (len(null) + 1)))
T = Y.groupby("target_gene").agg(pred=("pred", "first"), n_ab=("antibody_id", "size"), rate_near10=("kop_near10", "mean"), ecn=("ecn_at_pred", "first"), cls=("class_at_pred", "first"), n10=("n_within_10pct", "first")).reset_index()
T["rate_nonsuccess"] = T.target_gene.map(Y.groupby("target_gene").wb_outcome.apply(lambda x: float((~x.str.startswith("specific")).mean())))
r1 = spearmanr(T.ecn, T.rate_near10); r2 = spearmanr(T.ecn, T.rate_nonsuccess); r3 = spearmanr(T.n10, T.rate_near10)
res.update(per_target_spearman_ecn_vs_sameSizeWrongBand=float(r1[0]), P1=float(r1[1]), per_target_spearman_ecn_vs_nonsuccess=float(r2[0]), P2=float(r2[1]),
           per_target_spearman_window10pct_count_vs_sameSizeWrongBand=float(r3[0]), P3=float(r3[1]))
hi = T.cls == "high"; res.update(targets_high=int(hi.sum()), targets_not_high=int((~hi).sum()), rate_near10_high_targets=float(T.rate_near10[hi].mean()), rate_near10_nonhigh_targets=float(T.rate_near10[~hi].mean()))
if hi.sum() and (~hi).sum(): res["P_mannwhitney_high_vs_nonhigh"] = float(mannwhitneyu(T.rate_near10[hi], T.rate_near10[~hi]).pvalue)
x = np.log(Y.ecn_at_pred.to_numpy(float) + 1).reshape(-1, 1); yv = Y.kop_near10.to_numpy(int); groups = Y.target_gene.to_numpy(); ug = np.unique(groups); slopes = []
for _ in range(2000):
    sel = rng.choice(ug, len(ug)); idx = np.concatenate([np.where(groups == gg)[0] for gg in sel])
    if yv[idx].min() == yv[idx].max(): continue
    slopes.append(LogisticRegression(C=1e6, max_iter=1000).fit(x[idx], yv[idx]).coef_[0][0])
res.update(antibody_logit_slope_per_log_ecn=float(LogisticRegression(C=1e6, max_iter=1000).fit(x, yv).coef_[0][0]), slope_CI95=[float(np.percentile(slopes, 2.5)), float(np.percentile(slopes, 97.5))])
Y.drop(columns=["kop"]).assign(ko_persistent_bands=[";".join(map(str, b)) for b in Y.kop]).to_csv(out / "antibody_level.tsv", sep="\t", index=False); T.to_csv(out / "target_level.tsv", sep="\t", index=False)
(out / "ycharos_results.json").write_text(json.dumps(res, indent=1, default=float))
for k, v in res.items(): print(f"{k}: {v}")
