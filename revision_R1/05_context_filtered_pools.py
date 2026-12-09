"""Step 5: the atlas recomputed for candidate pools restricted to biologically relevant subsets.

The atlas treats every proteome entry as a possible candidate. Here the pool is restricted to
 (i) genes expressed (HPA consensus RNA >= 1 nTPM) in each of the HPA tissues and in selected cell lines,
 (ii) proteins annotated (UniProt) to a major subcellular compartment (relevant for fractionated lysates),
 (iii) proteins with at least one antibody listed in HPA / Antibodypedia / CPTC (a proxy only; WB-validation status is not available in bulk).
For every pool the bin table, priority classes and Gaussian ambiguity are recomputed with the released scoring code.
Outputs: results/05_context_pools/
"""
import sys, zipfile, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import spearmanr
import warnings; warnings.filterwarnings("ignore")
out = RES / "05_context_pools"; out.mkdir(parents=True, exist_ok=True); INP = REV / "inputs"
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
uf = pd.read_csv(INP / "human_uniprot_features.tsv", sep="\t", low_memory=False).rename(columns={"Entry": "accession"})
df = df.merge(uf[["accession", "Subcellular location [CC]", "Antibodypedia", "CPTC", "HPA"]], on="accession", how="left")
case = ["ACTB", "MAPK14", "MAPK11", "MAPK13", "MAP2K3", "MAPK3", "JUN", "JUNB", "JUND", "CCNA2", "FOSL1", "HSPB1", "GAPDH"]
case_mw = df.set_index("g").loc[case, "mw_kda"].to_numpy(float)
full_t, _ = bin_table(df); full_t["score"] = score(full_t); full_t["prio"] = classify(full_t.score); full_hi = set(full_t.start[full_t.prio == "high"])
full_ecn_median = float(np.median(df.mw_effective_candidate_number))

def summ(sub, label, kind):
    """Bin table, priorities and ECN summary for one candidate pool (skipped below 500 proteins); also returns its ECN curve as % of pool size."""
    m = sub.mw_kda.to_numpy(float); n = len(sub)
    if n < 500: return None, None
    t, _ = bin_table(sub); t["score"] = score(t); t["prio"] = classify(t.score); hi = t[t.prio == "high"]
    g, e = grid_landscape(m, 1.0); pk, a, b, mx = high_region(g, e, 0.8)
    ecn = ecn_at(m, m, 1.0); top = t.sort_values("score", ascending=False).iloc[0]
    com = t.set_index("start").score.index.intersection(full_t.set_index("start").index)
    ecn_case = ecn_at(case_mw, m, 1.0)
    return dict(kind=kind, pool=label, n_candidates=n, pct_of_full_proteome=100 * n / len(df), ECN_median=float(np.median(ecn)), ECN_median_over_pool_size_pct=100 * float(np.median(ecn)) / n,
                ECN_median_change_vs_full_pct=100 * (float(np.median(ecn)) / full_ecn_median - 1), landscape_peak_mw=pk, landscape_region80=f"{a:g}-{b:g}", n_markers=int(t.M.sum()), n_signalling=int(t.S.sum()),
                n_bins=len(t), pct_proteins_in_high=100 * hi.N.sum() / n, top_scoring_bin=f"{top.start:g}-{top.end:g}", spearman_bin_score_vs_full=float(spearmanr(t.set_index("start").loc[com, "score"], full_t.set_index("start").loc[com, "score"])[0]),
                jaccard_high_vs_full=jaccard(set(hi.start), full_hi), ECN_at_case_masses_median=float(np.median(ecn_case)), ECN_at_case_masses_over_full=float(np.median(ecn_case) / np.median(ecn_at(case_mw, df.mw_kda.to_numpy(float), 1.0)))), (g, e / n * 100)

rows, curves = [], {}
r, c = summ(df, "full proteome (as submitted)", "reference"); rows.append(r); curves["full proteome"] = c
# (i) expression (HPA consensus tissues, then cell lines)
with zipfile.ZipFile(INP / "hpa_rna_tissue_consensus.tsv.zip") as z: tis = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
tis["g"] = tis["Gene name"].str.upper(); print("HPA tissue columns", list(tis.columns), "tissues", tis.Tissue.nunique(), flush=True)
cov = df.g.isin(set(tis.g)).mean(); print("fraction of atlas genes found in HPA:", round(cov, 3))
for tname, gg in tis.groupby("Tissue"):
    exp = set(gg.loc[gg.nTPM >= 1, "g"]); sub = df[df.g.isin(exp)]
    r, c = summ(sub, f"expressed in {tname} (>=1 nTPM)", "tissue_expression")
    if r: r["hpa_gene_coverage_of_atlas"] = cov; rows.append(r); curves[tname] = c
any_expr = set(tis.loc[tis.nTPM >= 1, "g"]); r, c = summ(df[df.g.isin(any_expr)], "expressed in >=1 tissue (>=1 nTPM)", "tissue_expression"); rows.append(r)
cl_path = INP / "hpa_rna_celline.tsv.zip"
try:
    with zipfile.ZipFile(cl_path) as z: cl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=lambda x: x in ("Gene name", "Cell line", "nTPM", "TPM", "pTPM"))
    ncol = "nTPM" if "nTPM" in cl.columns else ("pTPM" if "pTPM" in cl.columns else "TPM"); cl["g"] = cl["Gene name"].str.upper()
    for cname in ["HEK 293", "HeLa", "MCF7", "HepG2", "A549", "Jurkat", "U-2 OS", "K-562", "SH-SY5Y", "HaCaT"]:
        gg = cl[cl["Cell line"] == cname]
        if len(gg) == 0: continue
        exp = set(gg.loc[gg[ncol] >= 1, "g"]); r, c = summ(df[df.g.isin(exp)], f"expressed in {cname} (>=1 {ncol})", "cell_line_expression")
        if r: rows.append(r); curves[cname] = c
except Exception as ex: print("cell line file problem:", ex)
# (ii) subcellular compartments
def loc_text(s): return (s.split("Note=")[0] if isinstance(s, str) else "")
L = df["Subcellular location [CC]"].map(loc_text)
comp = {"nucleus": r"\bNucle", "cytoplasm/cytosol": r"\bCytoplasm|cytosol", "mitochondrion": r"Mitochondri", "endoplasmic reticulum": r"Endoplasmic reticulum", "Golgi": r"Golgi", "plasma membrane (cell membrane)": r"Cell membrane",
        "secreted": r"Secreted", "any membrane annotation": r"[Mm]embrane"}
for k, rx in comp.items():
    r, c = summ(df[L.str.contains(rx, regex=True, na=False)], f"UniProt compartment: {k}", "subcellular"); 
    if r: rows.append(r); curves["loc:" + k] = c
# (iii) antibody listings (proxy for antibody availability)
for col, lab in [("HPA", "HPA antibody entry"), ("Antibodypedia", "Antibodypedia entry"), ("CPTC", "CPTC antibody reagent")]:
    r, c = summ(df[df[col].notna()], f"proteins with {lab}", "antibody_listing_proxy")
    if r: rows.append(r)
r, c = summ(df[df.Antibodypedia.notna() | df.HPA.notna() | df.CPTC.notna()], "proteins with any antibody listing (HPA/Antibodypedia/CPTC)", "antibody_listing_proxy"); rows.append(r)
R = pd.DataFrame(rows); R.to_csv(out / "context_pool_summary.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(R[["kind", "pool", "n_candidates", "ECN_median", "ECN_median_over_pool_size_pct", "ECN_median_change_vs_full_pct", "landscape_peak_mw", "landscape_region80", "pct_proteins_in_high", "top_scoring_bin", "spearman_bin_score_vs_full", "jaccard_high_vs_full", "ECN_at_case_masses_over_full"]].round(2).to_string())
print("done")
