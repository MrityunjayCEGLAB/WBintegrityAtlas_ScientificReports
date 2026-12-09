"""Step 2: contribution of the biological annotations to the audit scores beyond protein density.

A. Discrete 2-kDa framework: density-only vs full score (rank agreement, class agreement, term-wise variance share), permutation null in
   which annotation labels are shuffled across proteins (density preserved), and per-bin annotation enrichment (hypergeometric + BH-FDR).
B. Continuous framework: rho(MW ambiguity, contextual burden) with and without the ambiguity component; permutation null for that
   correlation (how much of the observed 0.957 follows from the construction of the index); alternative component weights; density-adjusted annotation-enrichment curves.
Outputs: results/02_annotation_contribution/
"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from fastgauss import GaussSmoother
from scipy.stats import spearmanr, hypergeom
out = RES / "02_annotation_contribution"; out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261126)
NPERM_BIN, NPERM_CONT = 1000, 300

def annotation_arrays(df):
    """Marker and signalling flags, family memberships as a bit mask, number of families per protein, family names."""
    marker = df["is_marker"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    sig = df["is_signaling_prefix"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    fams = [[x.strip() for x in str(s).split(";") if x.strip()] if isinstance(s, str) else [] for s in df["families"]]
    names = sorted({f for l in fams for f in l}); bit = {n: i for i, n in enumerate(names)}
    mask = np.array([sum(1 << bit[f] for f in set(l)) for l in fams], dtype=np.int64)
    nfam = np.array([len(set(l)) for l in fams], dtype=float)
    return marker, sig, mask, nfam, names

# A. discrete 2-kDa framework
def bin_scores_from_arrays(binid, marker, sig, mask, nbins_index, order, starts, N, w=CODE_W):
    M = np.bincount(binid, weights=marker, minlength=nbins_index).astype(float)
    S = np.bincount(binid, weights=sig, minlength=nbins_index).astype(float)
    m_sorted = mask[order]
    orr = np.bitwise_or.reduceat(m_sorted, starts)
    F = np.array([bin(int(x)).count("1") for x in orr], dtype=float)
    return M, S, F

import os
rows_A, rows_perm, rows_enr = [], [], []
for sp in (SPECIES if not os.environ.get('WBR_SKIP_A') else []):
    df = load_atlas(sp); t, d = bin_table(df); n_all = len(df)
    full = score(t); dens = score(t, dict(CODE_W, marker=0, signaling=0, family=0)); annot = score(t, dict(CODE_W, density=0))
    pf, pd_ = classify(full), classify(dens)
    # rank of the most crowded bin under each scheme
    crowd_i = int(np.argmax(t.N.to_numpy())); rank_full = int((full > full[crowd_i]).sum() + 1); rank_dens = int((dens > dens[crowd_i]).sum() + 1)
    # variance share of each term
    terms = dict(density=CODE_W["density"] * np.minimum(t.N, CODE_W["cap"]), marker=CODE_W["marker"] * t.M, signaling=CODE_W["signaling"] * t.S, family=CODE_W["family"] * t.F)
    vshare = {k: float(np.cov(v, full)[0, 1] / np.var(full, ddof=1)) for k, v in terms.items()}
    hi_f, hi_d = set(t.start[pf == "high"]), set(t.start[pd_ == "high"])
    rows_A.append(dict(species=sp, n_bins=len(t), spearman_full_vs_density_only=spearmanr(full, dens)[0], spearman_annotationterms_vs_N=spearmanr(annot, t.N)[0],
                       n_high_full=len(hi_f), n_high_density_only=len(hi_d), jaccard_high=jaccard(hi_f, hi_d), kappa_3class=cohen_kappa(pf, pd_),
                       bins_changing_class=int((pf != pd_).sum()), pct_proteins_in_bins_changing_class=100 * t.N[pf != pd_].sum() / n_all,
                       n_bins_N_ge_cap=int((t.N >= 400).sum()), n_high_bins_N_ge_cap=int(((t.N >= 400) & (pf == "high")).sum()),
                       top10_overlap=len(set(t.start.iloc[np.argsort(-full)[:10]]) & set(t.start.iloc[np.argsort(-dens)[:10]])),
                       top_bin_full=f"{t.start.iloc[int(np.argmax(full))]:g}-{t.end.iloc[int(np.argmax(full))]:g}", top_bin_density_only=f"{t.start.iloc[int(np.argmax(dens))]:g}-{t.end.iloc[int(np.argmax(dens))]:g}",
                       most_crowded_bin=f"{t.start.iloc[crowd_i]:g}-{t.end.iloc[crowd_i]:g}", rank_of_most_crowded_bin_full=rank_full, rank_of_most_crowded_bin_density_only=rank_dens,
                       var_share_density=vshare["density"], var_share_marker=vshare["marker"], var_share_signalling=vshare["signaling"], var_share_family=vshare["family"]))
    # per-bin enrichment of each annotation class over the expectation from bin size (hypergeometric, BH-FDR)
    marker, sig, mask, nfam, names = annotation_arrays(df)
    tag = (nfam > 0)
    for lab, flag in [("marker", marker), ("signalling", sig), ("family_tagged", tag)]:
        K = int(flag.sum()); ps = []
        for _, r in t.iterrows():
            k = int(flag[(d.bin == r.bin).to_numpy()].sum()); ps.append((r.bin, k, hypergeom.sf(k - 1, n_all, K, int(r.N)) if k > 0 else 1.0, K * r.N / n_all))
        pv = np.array([p[2] for p in ps]); o = np.argsort(pv); q = np.empty_like(pv); mn = 1.0
        for rank, i in zip(range(len(pv), 0, -1), o[::-1]): mn = min(mn, pv[i] * len(pv) / rank); q[i] = mn
        for (b, k, p, e), qq in zip(ps, q):
            if k > 0 and qq < 0.05: 
                r = t[t.bin == b].iloc[0]
                rows_enr.append(dict(species=sp, annotation=lab, bin=f"{r.start:g}-{r.end:g} kDa", N=int(r.N), observed=k, expected=round(e, 2), fold=round(k / e, 2), p=p, fdr=qq))
    # permutation null (annotation rows shuffled jointly across proteins; MW, density unchanged)
    order = np.argsort(d.bin.to_numpy(), kind="stable"); binid_s = d.bin.to_numpy()[order]; ub, starts = np.unique(binid_s, return_index=True)
    mp = {b: i for i, b in enumerate(ub)}; binidx = np.array([mp[b] for b in d.bin.to_numpy()]); Nvec = np.bincount(binidx).astype(float)
    obs_pct_high = 100 * t.N[pf == "high"].sum() / n_all; obs_top = full.max()
    pct, tops, jac, rho = [], [], [], []
    for _ in range(NPERM_BIN):
        pi = rng.permutation(n_all)
        M = np.bincount(binidx, weights=marker[pi], minlength=len(ub)).astype(float); S = np.bincount(binidx, weights=sig[pi], minlength=len(ub)).astype(float)
        orr = np.bitwise_or.reduceat(mask[pi][order], starts); F = np.array([bin(int(x)).count("1") for x in orr], float)
        sc = CODE_W["density"] * np.minimum(Nvec, 400) + 5.0 * M + 1.5 * S + 0.75 * F; pr = classify(sc)
        pct.append(100 * Nvec[pr == "high"].sum() / n_all); tops.append(sc.max()); jac.append(jaccard(set(np.where(pr == "high")[0]), set(np.where(pf == "high")[0]))); rho.append(spearmanr(sc, full)[0])
    pct, tops, jac, rho = map(np.array, (pct, tops, jac, rho))
    rows_perm.append(dict(species=sp, n_perm=NPERM_BIN, observed_pct_proteins_in_high=obs_pct_high, null_pct_mean=pct.mean(), null_pct_p2_5=np.percentile(pct, 2.5), null_pct_p97_5=np.percentile(pct, 97.5),
                          p_null_ge_observed_pct=float((np.sum(pct >= obs_pct_high) + 1) / (NPERM_BIN + 1)), observed_top_score=obs_top, null_top_score_mean=tops.mean(), null_top_score_p97_5=np.percentile(tops, 97.5),
                          p_null_top_ge_observed=float((np.sum(tops >= obs_top) + 1) / (NPERM_BIN + 1)), null_jaccard_high_vs_observed_mean=jac.mean(), null_spearman_vs_observed_mean=rho.mean()))
    print(sp, "A done", flush=True)
if rows_A:
    pd.DataFrame(rows_A).to_csv(out / "A1_density_only_vs_full_bin_score.tsv", sep="\t", index=False)
    pd.DataFrame(rows_perm).to_csv(out / "A2_permutation_null_annotation_shuffle.tsv", sep="\t", index=False)
    pd.DataFrame(rows_enr).to_csv(out / "A3_bins_with_annotation_enrichment_FDR05.tsv", sep="\t", index=False)

# B. continuous framework
from contextual import context_percentiles, burden, make_grid
rows_B, rows_W = [], []
for sp in SPECIES:
    df = load_atlas(sp); m = df.mw_kda.to_numpy(float); n = len(m)
    marker, sig, mask, nfam, names = annotation_arrays(df)
    ecn = df.mw_effective_candidate_number.to_numpy(float) if "mw_effective_candidate_number" in df else ecn_at(m, m, 1.0)
    amb = pd.Series(ecn).rank(method="average", pct=True).to_numpy()
    gs = GaussSmoother(m, 1.0, cell=0.01)
    pcts = context_percentiles(gs, m, marker, sig, nfam); b0 = burden(amb, pcts)
    a_only = burden(amb, pcts, (0, 1, 1, 1))
    obs_rho = spearmanr(amb, b0)[0]
    # permutation null of the ambiguity-burden correlation (0.957 in human; annotation rows shuffled jointly)
    nulls, nulls_a = [], []
    for _ in range(NPERM_CONT if sp in ("human", "yeast") else 100):
        pi = rng.permutation(n); pc = context_percentiles(gs, m, marker[pi], sig[pi], nfam[pi]); nulls.append(spearmanr(amb, burden(amb, pc))[0]); nulls_a.append(spearmanr(amb, burden(amb, pc, (0, 1, 1, 1)))[0])
    nulls, nulls_a = np.array(nulls), np.array(nulls_a)
    top = lambda x: set(np.where(x >= np.quantile(x, 0.90))[0])
    rows_B.append(dict(species=sp, n=n, rho_amb_vs_burden_observed=obs_rho, rho_amb_vs_annotation_only_index_observed=spearmanr(amb, a_only)[0],
                       null_rho_amb_vs_burden_mean=nulls.mean(), null_rho_p2_5=np.percentile(nulls, 2.5), null_rho_p97_5=np.percentile(nulls, 97.5),
                       null_rho_amb_vs_annot_only_mean=nulls_a.mean(), n_perm=len(nulls),
                       top_decile_jaccard_burden_vs_ambiguity=jaccard(top(b0), top(amb)), pct_top_decile_burden_proteins_not_in_top_decile_ambiguity=100 * (1 - len(top(b0) & top(amb)) / len(top(b0))),
                       median_burden_score_0_100=100 * float(np.median(b0)),
                       median_burden_score_if_percentile_taken_among_proteins=100 * float(np.median(burden(amb, [pd.Series(p).rank(pct=True).to_numpy() for p in (pd.Series(pcts[0]), pd.Series(pcts[1]), pd.Series(pcts[2]))])))))
    for lab, w in [("default 1:1:1:1", (1, 1, 1, 1)), ("ambiguity only 1:0:0:0", (1, 0, 0, 0)), ("annotations only 0:1:1:1", (0, 1, 1, 1)), ("ambiguity x2 2:1:1:1", (2, 1, 1, 1)),
                   ("ambiguity x3 3:1:1:1", (3, 1, 1, 1)), ("annotations x2 1:2:2:2", (1, 2, 2, 2)), ("marker only 1:1:0:0", (1, 1, 0, 0)), ("signalling only 1:0:1:0", (1, 0, 1, 0)), ("family only 1:0:0:1", (1, 0, 0, 1))]:
        b = burden(amb, pcts, w)
        rows_W.append(dict(species=sp, weights=lab, spearman_vs_default=spearmanr(b, b0)[0], top_decile_jaccard_vs_default=jaccard(top(b), top(b0)), spearman_vs_ambiguity=spearmanr(b, amb)[0],
                           kDa_of_peak_median_burden=float(pd.Series(b).groupby((m // 2).astype(int)).median().idxmax() * 2)))
    print(sp, "B done", flush=True)
pd.DataFrame(rows_B).to_csv(out / "B1_continuous_correlation_and_null.tsv", sep="\t", index=False)
pd.DataFrame(rows_W).to_csv(out / "B2_contextual_component_weights.tsv", sep="\t", index=False)

# C. density-adjusted enrichment curves (all species)
G = np.arange(0, 150.25, 0.25); curves = []
for sp in SPECIES:
    df = load_atlas(sp); m = df.mw_kda.to_numpy(float); n = len(m); marker, sig, mask, nfam, names = annotation_arrays(df)
    gs = GaussSmoother(m, 1.0, cell=0.01); obs = {k: gs.at(gs.smooth(v.astype(float)), G) for k, v in (("marker", marker), ("signalling", sig), ("family_memberships", nfam))}
    nu = {k: [] for k in obs}
    for _ in range(500):
        pi = rng.permutation(n)
        for k, v in (("marker", marker), ("signalling", sig), ("family_memberships", nfam)): nu[k].append(gs.at(gs.smooth(v[pi].astype(float)), G))
    dens = gs.at(gs.smooth(np.ones(n)), G)
    for k in obs:
        arr = np.array(nu[k]); exp = arr.mean(0); lo, hi = np.percentile(arr, [2.5, 97.5], axis=0)
        sel = dens > 20     # ignore sparsely populated regions
        curves.append(pd.DataFrame(dict(species=sp, annotation=k, mw_kda=G, observed_mass=obs[k], expected_mass=exp, null_p2_5=lo, null_p97_5=hi, local_density=dens, enrichment=np.where(exp > 0, obs[k] / np.maximum(exp, 1e-9), np.nan), significant_up=(obs[k] > hi) & sel, significant_down=(obs[k] < lo) & sel)))
cur = pd.concat(curves); cur.to_csv(out / "C1_density_adjusted_annotation_enrichment_curves.tsv", sep="\t", index=False)
summ = []
for (sp, k), g in cur.groupby(["species", "annotation"]):
    summ.append(dict(species=sp, annotation=k, pct_of_0_150kDa_grid_significantly_enriched=100 * g.significant_up.mean(), pct_significantly_depleted=100 * g.significant_down.mean(),
                     ))
pd.DataFrame(summ).to_csv(out / "C2_enrichment_summary.tsv", sep="\t", index=False)
print("done")
