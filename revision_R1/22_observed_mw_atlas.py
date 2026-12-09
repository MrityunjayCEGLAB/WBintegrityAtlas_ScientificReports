"""Step 22: the atlas on the observed (apparent) SDS-PAGE molecular weight instead of the theoretical mass.

Source: PUMBA (Mylonas et al. 2023 J Mol Biol 435:167933; PRIDE PXD026750, CC0): whole-lane 1D SDS-PAGE cut into ~46 slices, LC-MS/MS of each slice,
internal MW calibration; HeLa, HEK293, HCT116, U2OS, K562. Per protein: median main-peak apparent MW over runs (inputs/observed_mw/derived/pumba_apparent_mw.tsv,
from the sources documented in inputs/observed_mw/SOURCES.md). The scale is MS-calibrated and compressed above ~100 kDa relative to marker ladders.
Analyses (human; proteins matched by UniProt accession; main analysis uses proteins seen in >= 3 runs and log10 SD <= 0.05, i.e. reproducible single-peak migration):
 A. Agreement of observed and theoretical masses (shift distribution).
 B. Same proteins, two atlases: bins/scores/classes and the ECN landscape recomputed with theoretical vs observed masses (measured subset only).
 C. Editor's view: neighbourhood class of the released atlas at the protein's theoretical mass vs at its observed band position (does the flag change?).
 D. Hybrid full-proteome atlas: observed mass where measured, theoretical elsewhere, vs the released atlas.
 E. Documented relabelling pairs: |dMW| with observed masses where both proteins are measured.
Outputs: results/22_observed_mw/"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "22_observed_mw"; out.mkdir(parents=True, exist_ok=True)
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[pu.organism == "human"]
df = load_atlas("human").reset_index(drop=True); df["acc"] = df.accession.astype(str)
m = df.merge(pu[["accession", "apparent_mw_kda_median", "log10_sd", "n_runs", "runs_with_secondary_peak"]], left_on="acc", right_on="accession", how="left")
m["obs"] = m.apparent_mw_kda_median; meas_all = m.obs.notna(); good = meas_all & (m.n_runs >= 3) & (m.log10_sd <= 0.05)
res = dict(n_atlas=len(df), n_measured_any=int(meas_all.sum()), n_measured_reproducible=int(good.sum()))
r = (m.obs / m.mw_kda)[good]; dlt = (m.obs - m.mw_kda)[good]
res.update(spearman_obs_vs_theor=float(spearmanr(m.obs[good], m.mw_kda[good])[0]), median_ratio=float(r.median()), pct_ratio_within_10pct=100 * float((abs(r - 1) <= 0.10).mean()),
           pct_ratio_within_20pct=100 * float((abs(r - 1) <= 0.20).mean()), pct_heavier_25pct=100 * float((r > 1.25).mean()), pct_lighter_20pct=100 * float((r < 0.80).mean()),
           pct_abs_shift_gt_2kDa=100 * float((abs(dlt) > 2).mean()), pct_abs_shift_gt_5kDa=100 * float((abs(dlt) > 5).mean()),
           pct_ratio_within_20pct_20_80kDa=100 * float((abs(r[(m.mw_kda[good] >= 20) & (m.mw_kda[good] <= 80)] - 1) <= 0.20).mean()))
S = m[good].copy()
def atlas_stats(masses, sub):
    """Bin table, summary (share of proteins in high bins, top bin, ECN peak) and per-protein class for the given masses."""
    d = sub.copy(); d["mw_kda"] = masses; t, _ = bin_table(d); s = score(t); c = classify(s)
    b = np.floor(d.mw_kda / 2).astype(int); cm = dict(zip(t.bin, c)); g, e = grid_landscape(d.mw_kda.to_numpy(float), 1.0, max_mw=300)
    pk = high_region(g, e)
    return t.assign(score=s, cls=c), dict(pct_proteins_high=100 * float(np.mean([cm[x] == "high" for x in b])), top_bin=f"{t.start[np.argmax(s)]:.0f}-{t.end[np.argmax(s)]:.0f}",
                                         ecn_peak_kda=pk[0], ecn_region80=f"{pk[1]:.2f}-{pk[2]:.2f}"), np.array([cm[x] for x in b])
tT, sT, clsT = atlas_stats(S.mw_kda.to_numpy(float), S); tO, sO, clsO = atlas_stats(S.obs.to_numpy(float), S)
jt = tT.merge(tO, on="bin", suffixes=("_t", "_o"))
res.update({f"subset_theoretical_{k}": v for k, v in sT.items()}); res.update({f"subset_observed_{k}": v for k, v in sO.items()})
res["subset_bin_score_spearman_common_bins"] = float(spearmanr(jt.score_t, jt.score_o)[0]); res["subset_protein_class_concordance_pct"] = 100 * float((clsT == clsO).mean())
res["subset_kappa_protein_class"] = float(cohen_kappa(clsT, clsO))
tR, _ = bin_table(df); sR = score(tR); cR = classify(sR); cmap = dict(zip(tR.bin, cR))
cl_th = np.array([cmap.get(int(np.floor(x / 2)), "routine") for x in S.mw_kda]); cl_ob = np.array([cmap.get(int(np.floor(x / 2)), "routine") for x in S.obs])
res.update(editor_view_class_same_pct=100 * float((cl_th == cl_ob).mean()), editor_view_high_at_theoretical_pct=100 * float((cl_th == "high").mean()), editor_view_high_at_observed_pct=100 * float((cl_ob == "high").mean()),
           editor_view_high_to_nonhigh_pct=100 * float(((cl_th == "high") & (cl_ob != "high")).mean()), editor_view_nonhigh_to_high_pct=100 * float(((cl_th != "high") & (cl_ob == "high")).mean()),
           editor_view_high_and_high_pct_of_high=100 * float(((cl_th == "high") & (cl_ob == "high")).sum() / max((cl_th == "high").sum(), 1)))
mwall = df.mw_kda.to_numpy(float); e_th = ecn_at(S.mw_kda.to_numpy(float), mwall); e_ob = ecn_at(S.obs.to_numpy(float), mwall)
res.update(editor_view_ecn_spearman=float(spearmanr(e_th, e_ob)[0]), editor_view_median_ecn_theoretical=float(np.median(e_th)), editor_view_median_ecn_observed=float(np.median(e_ob)))
pd.crosstab(pd.Series(cl_th, name="class_at_theoretical"), pd.Series(cl_ob, name="class_at_observed")).to_csv(out / "editor_view_class_crosstab.tsv", sep="\t")
H = m.copy(); H["mw_kda"] = np.where(good, H.obs, H.mw_kda); tH, sH, clsH = atlas_stats(H.mw_kda.to_numpy(float), H.drop(columns=["obs"]))
jr = tR.assign(score=sR).merge(tH, on="bin", suffixes=("_r", "_h")); hiR = set(tR.bin[cR == "high"]); hiH = set(tH.bin[tH.cls == "high"])
res.update({f"hybrid_{k}": v for k, v in sH.items()}); res.update(hybrid_bin_score_spearman=float(spearmanr(jr.score_r, jr.score_h)[0]), hybrid_jaccard_high_bins=len(hiR & hiH) / len(hiR | hiH),
           released_pct_proteins_high=100 * float(np.mean([cmap[int(np.floor(x / 2))] == "high" for x in df.mw_kda])))
P = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t"); g2o = dict(zip(m.gene_primary.fillna("").str.upper()[good], m.obs[good]))
P["obs_claimed"] = P.claimed.map(g2o); P["obs_source"] = P.source.map(g2o); Pb = P.dropna(subset=["obs_claimed", "obs_source"]).copy()
Pb["key"] = [tuple(sorted(x)) for x in zip(Pb.claimed, Pb.source)]; Pb = Pb.drop_duplicates("key").drop(columns="key")   # unique unordered pairs
Pb["abs_delta_obs"] = (Pb.obs_claimed - Pb.obs_source).abs()
if len(Pb):
    res.update(pairs_both_measured=len(Pb), pairs_median_abs_delta_theoretical=float(Pb.abs_delta_kda.median()), pairs_median_abs_delta_observed=float(Pb.abs_delta_obs.median()),
               pairs_within_5kDa_theoretical_pct=100 * float((Pb.abs_delta_kda <= 5).mean()), pairs_within_5kDa_observed_pct=100 * float((Pb.abs_delta_obs <= 5).mean()))
Pb.to_csv(out / "pairs_observed_mw.tsv", sep="\t", index=False)
m.loc[good, ["acc", "gene_primary", "mw_kda", "obs", "n_runs", "log10_sd"]].assign(class_at_theoretical=cl_th, class_at_observed=cl_ob, ecn_theoretical=e_th, ecn_observed=e_ob).to_csv(out / "protein_level_observed_vs_theoretical.tsv", sep="\t", index=False)
pd.DataFrame([res]).T.rename(columns={0: "value"}).to_csv(out / "observed_mw_summary.tsv", sep="\t")
for k, v in res.items(): print(f"{k}: {v}")
