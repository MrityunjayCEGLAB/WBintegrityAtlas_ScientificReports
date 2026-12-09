"""Step 1: sensitivity of the bin-level audit scores and the ECN landscape to the analysis parameters.

(a) one-at-a-time and random perturbation of the four scoring weights and of the density cap
(b) bin width and bin-edge offset
(c) percentile priority thresholds
(d) Gaussian smoothing width sigma (and the hard-window tolerance)
(e) the weights printed in Eq. 1 of the submitted manuscript (which differ from those in the code), as a check that they change no conclusion
Run for the human proteome (primary) and the five additional proteomes. Outputs: results/01_sensitivity/
"""
import sys, itertools, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "01_sensitivity"; out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261125)
D = {sp: load_atlas(sp) for sp in SPECIES}

def summarize(t, sc, ref_t=None, ref_sc=None, label=""):
    """Summarise a scoring scheme on bin table t (columns start, end, N, ...), optionally against a reference scheme."""
    pr = classify(sc); hi = t[pr == "high"]
    row = dict(label=label, n_bins=len(t), n_high=len(hi), pct_proteins_high=100 * hi.N.sum() / t.N.sum(),
               top_bin=f"{t.start.iloc[int(np.argmax(sc))]:g}-{t.end.iloc[int(np.argmax(sc))]:g}",
               median_mw_in_high=float(np.average((hi.start + hi.end) / 2, weights=hi.N)) if len(hi) else np.nan)
    if ref_t is not None:
        row["spearman_vs_ref"] = spearmanr(sc, ref_sc)[0]
        row["jaccard_high_vs_ref"] = jaccard(hi.start.round(3), ref_t.start[classify(ref_sc) == "high"].round(3))
        top5 = set(t.start.iloc[np.argsort(-np.asarray(sc))[:5]].round(3)); top5r = set(ref_t.start.iloc[np.argsort(-np.asarray(ref_sc))[:5]].round(3))
        row["top5_overlap"] = len(top5 & top5r)
        row["top10_overlap"] = len(set(t.start.iloc[np.argsort(-np.asarray(sc))[:10]].round(3)) & set(ref_t.start.iloc[np.argsort(-np.asarray(ref_sc))[:10]].round(3)))
    return row

# (a) scoring weights and density cap
W_SCHEMES = {
    "reference (code: 0.05/5.0/1.5/0.75, cap 400)": CODE_W,
    "printed Eq.1 of submitted manuscript (0.06/4.0/1.75/0.25)": PRINTED_W,
    "density only": dict(density=0.05, marker=0, signaling=0, family=0, cap=400),
    "density only, uncapped": dict(density=0.05, marker=0, signaling=0, family=0, cap=10**9),
    "annotations only (no density)": dict(density=0, marker=5.0, signaling=1.5, family=0.75, cap=400),
    "equal weights (1/1/1/1)": dict(density=1, marker=1, signaling=1, family=1, cap=400),
    "no cap": dict(CODE_W, cap=10**9), "cap 200": dict(CODE_W, cap=200), "cap 800": dict(CODE_W, cap=800),
    "density x0.5": dict(CODE_W, density=0.025), "density x2": dict(CODE_W, density=0.10),
    "marker x0.5": dict(CODE_W, marker=2.5), "marker x2": dict(CODE_W, marker=10.0),
    "signalling x0.5": dict(CODE_W, signaling=0.75), "signalling x2": dict(CODE_W, signaling=3.0),
    "family x0.5": dict(CODE_W, family=0.375), "family x2": dict(CODE_W, family=1.5),
}
rows_w, rows_rand = [], []
NDRAW = 5000
for sp, df in D.items():
    t, _ = bin_table(df); ref = score(t)
    for lab, w in W_SCHEMES.items():
        r = summarize(t, score(t, w), t, ref, lab); r["species"] = sp; rows_w.append(r)
    # random perturbation: each weight multiplied by a log-uniform factor in [1/3, 3]; cap drawn from {100,200,400,800,inf}
    from scipy.stats import rankdata
    Nn, Mm, Ss, Ff = t.N.to_numpy(float), t.M.to_numpy(float), t.S.to_numpy(float), t.F.to_numpy(float); st, en = t.start.to_numpy(), t.end.to_numpy()
    refv = ref.to_numpy(float); refr = rankdata(refv); ref_hi = refv >= np.quantile(refv, 0.90); ref_top5 = set(st[np.argsort(-refv)[:5]])
    res = []
    for _ in range(NDRAW):
        f = np.exp(rng.uniform(np.log(1 / 3), np.log(3), 4)); cap = rng.choice([100, 200, 400, 800, 10**9])
        sc = CODE_W["density"] * f[0] * np.minimum(Nn, cap) + CODE_W["marker"] * f[1] * Mm + CODE_W["signaling"] * f[2] * Ss + CODE_W["family"] * f[3] * Ff
        hi = sc >= np.quantile(sc, 0.90); i = int(np.argmax(sc)); o5 = np.argsort(-sc)[:5]
        res.append(dict(rho=np.corrcoef(rankdata(sc), refr)[0, 1], jacc=(hi & ref_hi).sum() / (hi | ref_hi).sum(), pct_high=100 * Nn[hi].sum() / Nn.sum(),
                        top_in_30_56=bool(30 <= st[i] < 56), top5_all_20_60=bool(((st[o5] >= 20) & (en[o5] <= 60)).all()), top5_overlap=len(set(st[o5]) & ref_top5)))
    r = pd.DataFrame(res)
    rows_rand.append(dict(species=sp, n_draws=NDRAW, rho_median=r.rho.median(), rho_p5=r.rho.quantile(.05), rho_min=r.rho.min(),
                          jaccard_high_median=r.jacc.median(), jaccard_high_p5=r.jacc.quantile(.05), jaccard_high_min=r.jacc.min(),
                          pct_high_median=r.pct_high.median(), pct_high_p5=r.pct_high.quantile(.05), pct_high_p95=r.pct_high.quantile(.95),
                          frac_top_bin_in_30_56kDa=r.top_in_30_56.mean(), frac_top5_all_within_20_60kDa=r.top5_all_20_60.mean(), top5_overlap_median=r.top5_overlap.median()))
    print(sp, "weights done")
pd.DataFrame(rows_w).to_csv(out / "S1a_weight_schemes_by_species.tsv", sep="\t", index=False)
pd.DataFrame(rows_rand).to_csv(out / "S1b_random_weight_perturbation_by_species.tsv", sep="\t", index=False)

# (b) bin width and bin-edge offset, then (c) percentile thresholds
rows_b = []
for sp, df in D.items():
    ref_t, ref_d = bin_table(df, 2.0, 0.0); ref_sc = score(ref_t); ref_pr = classify(ref_sc)
    ref_bin_of_protein = pd.Series(ref_pr, index=ref_t.bin).reindex(ref_d.bin).to_numpy()
    ref_high_prot = set(np.where(ref_bin_of_protein == "high")[0])
    for w_, off in [(1, 0), (1.5, 0), (2, 0), (2, 0.5), (2, 1.0), (2, 1.5), (2.5, 0), (3, 0), (4, 0), (5, 0)]:
        for capmode in ["cap400", "cap_scaled_to_width"]:
            t, d = bin_table(df, w_, off)
            cap = 400 if capmode == "cap400" else 200 * w_
            sc = score(t, dict(CODE_W, cap=cap)); pr = classify(sc)
            hi = t[pr == "high"]; prot_pr = pd.Series(pr, index=t.bin).reindex(d.bin).to_numpy(); hp = set(np.where(prot_pr == "high")[0])
            top = t.iloc[int(np.argmax(sc))]
            rows_b.append(dict(species=sp, width=w_, offset=off, cap=capmode, n_bins=len(t), n_high=len(hi), pct_bins_high=100 * len(hi) / len(t), pct_proteins_high=100 * hi.N.sum() / len(df),
                               top_bin=f"{top.start:g}-{top.end:g}", top_bin_center=(top.start + top.end) / 2, protein_level_jaccard_vs_2kDa=jaccard(hp, ref_high_prot),
                               mw_range_of_central_80pct_of_high_proteins=f"{np.percentile(d.mw[list(hp)],10):.1f}-{np.percentile(d.mw[list(hp)],90):.1f}"))
    print(sp, "bins done")
pd.DataFrame(rows_b).to_csv(out / "S2_bin_width_offset_by_species.tsv", sep="\t", index=False)

rows_c = []
for sp, df in D.items():
    t, d = bin_table(df); sc = score(t)
    ref_hi = set(t.start[classify(sc) == "high"])
    for el, hi_ in [(0.75, 0.90), (0.70, 0.85), (0.80, 0.95), (0.85, 0.95), (0.90, 0.975), (0.60, 0.80), (0.50, 0.75)]:
        pr = classify(sc, hi_q=hi_, el_q=el); hi = t[pr == "high"]; elv = t[pr == "elevated"]
        rows_c.append(dict(species=sp, elevated_pctile=el * 100, high_pctile=hi_ * 100, n_high=len(hi), pct_proteins_high=100 * hi.N.sum() / len(df),
                           pct_proteins_elevated_or_high=100 * (hi.N.sum() + elv.N.sum()) / len(df), jaccard_high_vs_default=jaccard(set(hi.start), ref_hi),
                           top_bin_unchanged=True))
pd.DataFrame(rows_c).to_csv(out / "S3_percentile_thresholds_by_species.tsv", sep="\t", index=False)
print("thresholds done")

# (d) Gaussian smoothing width sigma
rows_s, land = [], []
SIGMAS = [0.25, 0.5, 1.0, 2.0, 3.0, 5.0]
for sp, df in D.items():
    m = df.mw_kda.to_numpy(float); N = len(m)
    ref_e = df.mw_effective_candidate_number.to_numpy(float) if "mw_effective_candidate_number" in df else ecn_at(m, m, 1.0)
    for s in SIGMAS:
        g, e = grid_landscape(m, s)
        pk, a, b, mx = high_region(g, e, 0.8)
        pe = ecn_at(m, m, s)
        # 'top decile' of the continuous landscape restricted to 0-150 kDa
        sel = (g <= 150); thr = np.percentile(e[sel], 90); inreg = g[sel][e[sel] >= thr]
        rows_s.append(dict(species=sp, sigma_kda=s, peak_mw=pk, region80_lo=a, region80_hi=b, peak_ECN=mx, peak_ECN_over_N_pct=100 * mx / N,
                           median_protein_ECN=float(np.median(pe)), median_ECN_over_N_pct=100 * float(np.median(pe)) / N,
                           spearman_protein_ECN_vs_sigma1=spearmanr(pe, ref_e)[0],
                           top_decile_landscape_lo=float(inreg.min()), top_decile_landscape_hi=float(inreg.max()),
                           frac_proteins_in_top_decile_region=float(np.mean((m >= inreg.min()) & (m <= inreg.max())))))
        if sp == "human":
            land.append(pd.DataFrame(dict(sigma=s, mw_kda=g, ECN=e)))
    print(sp, "sigma done")
pd.DataFrame(rows_s).to_csv(out / "S4_sigma_sensitivity_by_species.tsv", sep="\t", index=False)
pd.concat(land).to_csv(out / "S4_human_landscapes_by_sigma.tsv", sep="\t", index=False)
# hard-window tolerance (proteins within +/- delta kDa)
rows_h = []
for sp, df in D.items():
    m = np.sort(df.mw_kda.to_numpy(float))
    for dl in [0.5, 1, 2, 3, 5]:
        cnt = np.searchsorted(m, m + dl, side="right") - np.searchsorted(m, m - dl, side="left")
        rows_h.append(dict(species=sp, delta_kda=dl, median_window_count=float(np.median(cnt)), median_window_pct_of_proteome=100 * float(np.median(cnt)) / len(m)))
pd.DataFrame(rows_h).to_csv(out / "S4b_hard_window_tolerance_by_species.tsv", sep="\t", index=False)
print("done")
