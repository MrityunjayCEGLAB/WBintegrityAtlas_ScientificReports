"""Step 20: effect of adding the genes listed in the original Methods text but missing from the released configuration files.

Marker: ACTG1. Signalling prefixes: KRAS, HRAS, NRAS, EGFR, ERBB, CTNNB, MYC, RAC (prefix matching exactly as the released tool does it).
Extended configuration files are written alongside the released ones (which stay unchanged), so that the tool can be run with them:
  configs/human_marker_genes_extended.tsv, configs/human_signaling_prefixes_extended.tsv
Outputs: results/20_extended_lists/"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
out = RES / "20_extended_lists"; out.mkdir(parents=True, exist_ok=True)
ADD_M = ["ACTG1"]; ADD_S = ["KRAS", "HRAS", "NRAS", "EGFR", "ERBB", "CTNNB", "MYC", "RAC"]
df = load_atlas("human"); g = df.gene_primary.fillna("").str.upper()
t0, _ = bin_table(df); s0 = score(t0); c0 = classify(s0)
d = df.copy(); oldS = d.is_signaling_prefix.astype(str).str.lower().eq("true")
d["is_marker"] = d.is_marker.astype(str).str.lower().eq("true") | g.isin(ADD_M)
addS = g.apply(lambda x: any(x.startswith(p) for p in ADD_S)); d["is_signaling_prefix"] = oldS | addS
t1, _ = bin_table(d); s1 = score(t1); c1 = classify(s1)
b = np.floor(df.mw_kda / 2).astype(int); m0 = dict(zip(t0.bin, c0)); m1 = dict(zip(t1.bin, c1))
hi0, hi1 = set(t0.start[c0 == "high"]), set(t1.start[c1 == "high"])
summary = dict(new_marker_proteins=int(g.isin(ADD_M).sum()), new_signalling_proteins=int((addS & ~oldS).sum()), new_signalling_genes="; ".join(sorted(g[addS & ~oldS])),
               spearman_bin_scores=float(spearmanr(s0, s1)[0]), bins_changing_class=int((c0 != c1).sum()), n_bins=len(c0), high_bins_before=len(hi0), high_bins_after=len(hi1),
               jaccard_high_bins=len(hi0 & hi1) / len(hi0 | hi1), top_bin_before=f"{t0.start[np.argmax(s0)]:.0f}-{t0.end[np.argmax(s0)]:.0f}", top_bin_after=f"{t1.start[np.argmax(s1)]:.0f}-{t1.end[np.argmax(s1)]:.0f}",
               top_score_before=float(s0.max()), top_score_after=float(s1.max()), pct_proteins_high_before=100 * float(np.mean([m0[x] == "high" for x in b])),
               pct_proteins_high_after=100 * float(np.mean([m1[x] == "high" for x in b])))
pd.DataFrame([summary]).T.rename(columns={0: "value"}).to_csv(out / "extended_lists_summary.tsv", sep="\t")
ch = t1[c0 != c1].assign(class_released=c0[c0 != c1], class_extended=c1[c0 != c1]); ch.to_csv(out / "bins_changing_class.tsv", sep="\t", index=False)
cfg = GH / "configs"
mk = pd.read_csv(cfg / "human_marker_genes.tsv", sep="\t"); sp = pd.read_csv(cfg / "human_signaling_prefixes.tsv", sep="\t")
pd.concat([mk, pd.DataFrame(dict(gene_symbol=ADD_M, category=["cytosolic loading control"], note=["gamma-actin; added in extended list (listed in original Methods text)"]))]).to_csv(cfg / "human_marker_genes_extended.tsv", sep="\t", index=False)
pd.concat([sp, pd.DataFrame(dict(prefix=ADD_S, category=["RAS signaling"] * 3 + ["EGFR/ERBB signaling"] * 2 + ["WNT signaling", "MYC", "RHO GTPase"], note=["added in extended list (listed in original Methods text)"] * len(ADD_S)))]).to_csv(cfg / "human_signaling_prefixes_extended.tsv", sep="\t", index=False)
for k, v in summary.items(): print(f"{k}: {v}")
print(ch[["start", "end", "N", "M", "S", "F", "class_released", "class_extended"]].to_string())
