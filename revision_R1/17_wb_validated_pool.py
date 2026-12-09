"""Step 17: candidate pool restricted to genes with >=1 antibody whose WB verification is 'supported'/'enhanced' in the Human Protein Atlas (v26 XML; CC BY 4.0).
Caveat: HPA's WB 'supported' call accepts a band within +-20% of the predicted size, so it is partly circular for molecular weight."""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "17_wb_validated_pool"; out.mkdir(parents=True, exist_ok=True)
A = pd.read_csv(REV / "inputs/antibody_groundtruth/wb_validated_antibody_targets.tsv", sep="\t", low_memory=False); print(A.columns.tolist())
df = load_atlas("human"); acc_ok = set(A.loc[A.n_antibodies_with_WB.fillna(0).astype(float) > 0, "uniprot_accession"].dropna()); gs_ok = set(A.loc[A.n_antibodies_with_WB.fillna(0).astype(float) > 0, "gene_symbol"].dropna().str.upper())
df["g"] = df.gene_primary.fillna("").str.upper(); sub = df[df.accession.isin(acc_ok) | df.g.isin(gs_ok)]
ref_t, _ = bin_table(df); ref_t["s"] = score(ref_t); ref_t["p"] = classify(ref_t.s)
rows = []
for lab, d in [("full proteome", df), ("HPA WB-supported/enhanced antibody", sub), ("complement (no WB-supported antibody)", df.drop(sub.index))]:
    m = d.mw_kda.to_numpy(float); t, _ = bin_table(d); t["s"] = score(t); t["p"] = classify(t.s); hi = t[t.p == "high"]; g, e = grid_landscape(m, 1.0); pk, a, b, mx = high_region(g, e, 0.8); ecn = ecn_at(m, m, 1.0)
    com = t.set_index("start").index.intersection(ref_t.set_index("start").index)
    rows.append(dict(pool=lab, n=len(d), ECN_median=float(np.median(ecn)), ECN_median_pct_of_pool=100 * float(np.median(ecn)) / len(d), landscape_peak=pk, region80=f"{a:g}-{b:g}", pct_in_high=100 * hi.N.sum() / len(d), top_bin=f"{t.sort_values('s').iloc[-1].start:g}",
                     spearman_bin_score_vs_full=float(spearmanr(t.set_index("start").loc[com, "s"], ref_t.set_index("start").loc[com, "s"])[0]), jaccard_high_vs_full=jaccard(set(hi.start), set(ref_t.start[ref_t.p == "high"]))))
R = pd.DataFrame(rows); R.to_csv(out / "wb_validated_pool.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(R.round(3).to_string())
