"""Step 5b: contribution of the chemosensory receptor families (olfactory, taste, vomeronasal) to the crowding near 35 kDa.

These seven-transmembrane proteins of about 35 kDa are rarely present in the lysates used for western blots.
Bin scores, priority classes and the Gaussian landscape are recomputed without them for every species.
Outputs: results/05_context_pools/
"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "05_context_pools"; out.mkdir(parents=True, exist_ok=True)
RX = r"olfactory receptor|taste receptor|vomeronasal receptor|trace amine"
rows = []
for sp in SPECIES:
    d = load_atlas(sp); isor = d.protein_name.fillna("").str.contains(RX, case=False, regex=True) | d.gene_primary.fillna("").str.match(r"^(OR\d|Or\d|OLFR|Olfr|TAS[12]R|Tas[12]r|VMN[12]R|Vmn[12]r)")
    for lab, sub in [("all proteins (as submitted)", d), ("excluding olfactory/taste/vomeronasal receptors", d[~isor])]:
        m = sub.mw_kda.to_numpy(float); t, _ = bin_table(sub); t["s"] = score(t); t["p"] = classify(t.s); hi = t[t.p == "high"]; g, e = grid_landscape(m, 1.0); pk, a, b, mx = high_region(g, e, 0.8)
        crowd = t.sort_values("N", ascending=False).iloc[0]; top = t.sort_values("s", ascending=False).iloc[0]
        rows.append(dict(species=sp, pool=lab, n=len(sub), n_removed=int(isor.sum()) if "excl" in lab else 0, pct_of_34_36_bin_removed=100 * float(isor[(d.mw_kda >= 34) & (d.mw_kda < 36)].mean()) if "excl" in lab else 0.0,
                         most_crowded_bin=f"{crowd.start:g}-{crowd.end:g} ({int(crowd.N)})", top_scoring_bin=f"{top.start:g}-{top.end:g}", pct_proteins_in_high=100 * hi.N.sum() / len(sub), n_high=len(hi),
                         landscape_peak_mw=pk, landscape_region80=f"{a:g}-{b:g}", ECN_peak=mx, ECN_median=float(np.median(ecn_at(m, m, 1.0))), ECN_median_over_N_pct=100 * float(np.median(ecn_at(m, m, 1.0))) / len(sub)))
R = pd.DataFrame(rows); R.to_csv(out / "chemosensory_receptor_exclusion_all_species.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(R.round(2).to_string())
