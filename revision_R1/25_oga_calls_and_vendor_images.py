"""Step 25: official YCharOS western-blot calls and problematic vendor validation images.
 A. Official YCharOS western-blot calls (Only Good Antibodies data feed, CC BY 4.0) versus our AI-assisted reading of the published YCharOS figures
    (inputs/ycharos/ycharos_wb_antibodies.tsv, used in step 23): agreement of the outcome classes, matched by RRID or by gene + catalogue number.
 B. Problematic vendor validation images (Richardson R & David S, Zenodo doi:10.5281/zenodo.22090940, CC BY 4.0; 18,944 images, 16 vendors):
    target protein parsed from the product title; molecular-weight priority class of the targets versus the proteome base rate; overlap with
    knockout-tested antibodies (whether antibodies with problematic vendor images are less often supported by YCharOS).
Outputs: results/25_antibody_datasets/
"""
import sys, json, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from wbr_engine import cohen_kappa
from scipy.stats import fisher_exact, binomtest
out = RES / "25_antibody_datasets"; out.mkdir(parents=True, exist_ok=True)
AM = REV / "inputs/antibody_manual"; RESULT = {}
nrr = lambda s: re.sub(r"[^A-Z0-9_]", "", str(s).upper().replace("RRID:", "")) if str(s) not in ("", "nan") else ""
ncat = lambda s: re.sub(r"[^a-z0-9]", "", str(s).lower())

# A. our reading of the YCharOS figures against the official calls
og = pd.read_csv(AM / "oga/oga_antibodies_flat.tsv", sep="\t"); og = og[og.oga_support_WB != "not_tested"].copy()
og["rr"] = og.rrid.map(nrr); og["key"] = og.gene.astype(str).str.upper() + "|" + og.antibody_name.map(ncat)
yc = pd.read_csv(REV / "inputs/ycharos/ycharos_wb_antibodies.tsv", sep="\t").fillna("")
yc = yc[yc.antibody_record_quality.str.startswith("curated") & ~yc.wb_outcome.str.startswith("not tested") & (yc.wb_outcome != "")].copy()
yc["rr"] = yc.rrid.map(nrr); yc["key"] = yc.target_gene.astype(str).str.upper() + "|" + yc.antibody_id.map(ncat)
byrr = og[og.rr != ""].drop_duplicates("rr").set_index("rr").oga_support_WB.to_dict(); bykey = og.drop_duplicates("key").set_index("key").oga_support_WB.to_dict()
yc["oga"] = [byrr.get(r) or bykey.get(k) for r, k in zip(yc.rr, yc.key)]
M = yc[yc.oga.notna()].copy()
ct = pd.crosstab(M.wb_outcome, M.oga); ct.to_csv(out / "A_our_reading_vs_official_calls.tsv", sep="\t")
ours_ok = M.wb_outcome.str.startswith("specific"); ours_fail = M.wb_outcome.str.startswith("failed")
RESULT["A"] = dict(n_curated=len(yc), n_matched=len(M), crosstab=ct.to_dict(),
                   pct_our_success_official_supportive=100 * float((M.oga[ours_ok] == "supportive").mean()),
                   pct_our_failed_official_not_supportive=100 * float((M.oga[ours_fail] == "not_supportive").mean()),
                   kappa_success_vs_rest=float(cohen_kappa(ours_ok.to_numpy(), (M.oga == "supportive").to_numpy())),
                   kappa_3class=float(cohen_kappa(M.wb_outcome.map(lambda s: "s" if s.startswith("specific") else "f" if s.startswith("failed") else "n").to_numpy(),
                                                  M.oga.map({"supportive": "s", "not_supportive": "f", "limited_support": "n"}).to_numpy())))
# step-23 result with the official calls: rate of same-size bands persisting in the knockout, by official class
A23 = pd.read_csv(RES / "23_ycharos/antibody_level.tsv", sep="\t")
kcol = [c for c in A23.columns if "near10" in c][0]
A23 = A23.merge(M[["antibody_id", "target_gene", "oga"]], on=["antibody_id", "target_gene"], how="inner") if "antibody_id" in A23 else A23.iloc[0:0]
if len(A23):
    RESULT["A_step23_by_official_class"] = A23.groupby("oga")[kcol].agg(["mean", "size"]).to_dict()

# B. problematic vendor images: target gene from the product title
R = pd.read_csv(AM / "richardson/260825_catch_all_spreadsheet.csv", dtype=str).fillna("")
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
cls = dict(zip(df.g, df.audit_priority.astype(str).str.lower())); mwg = dict(zip(df.g, df.mw_kda))
gi = pd.read_csv(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["Symbol", "Synonyms"]).fillna("-")
nm = lambda s: re.sub(r"[^a-z0-9]", "", s.lower())
amap = {}
for s, syn in zip(gi.Symbol.str.upper(), gi.Synonyms):
    if s not in cls: continue
    amap.setdefault(nm(s), set()).add(s)
for s, syn in zip(gi.Symbol.str.upper(), gi.Synonyms):
    if s not in cls or syn == "-": continue
    for a in syn.split("|"):
        if len(nm(a)) >= 3: amap.setdefault(nm(a), set()).add(s)
COMMON = {"p53": "TP53", "betaactin": "ACTB", "gapdh": "GAPDH", "alphatubulin": "TUBA1B", "betatubulin": "TUBB", "ecadherin": "CDH1", "ncadherin": "CDH2", "ki67": "MKI67",
          "egfr": "EGFR", "her2": "ERBB2", "pcna": "PCNA", "vimentin": "VIM", "bcl2": "BCL2", "bax": "BAX", "caspase3": "CASP3", "akt": "AKT1", "erk1": "MAPK3", "erk2": "MAPK1",
          "cmyc": "MYC", "stat3": "STAT3", "nfkbp65": "RELA", "p65": "RELA", "betacatenin": "CTNNB1", "lamina": "LMNA", "laminb1": "LMNB1", "histoneh3": "H3C1", "hsp90": "HSP90AA1", "hsp70": "HSPA1A"}
SYM = {nm(s): s for s in cls if s}
def target(title):
    for par in re.findall(r"\(([^()]{2,15})\)", title):            # e.g. 'Cytochrome P450 2C9 (CYP2C9) ...' -> CYP2C9
        if nm(par) in SYM: return SYM[nm(par)], "symbol in parentheses"
    t = re.split(r"\s+(?:Recombinant\s+)?(?:Rabbit\s+|Mouse\s+|Goat\s+)?(?:Monoclonal|Polyclonal|Recombinant|Antibody|antibody|mAb|pAb)\b", title)[0]
    t = re.sub(r"\(.*?\)", "", t).strip(" -,"); n = nm(t)
    if n in COMMON: return COMMON[n], "common"
    if n in amap and len(amap[n]) == 1: return next(iter(amap[n])), "symbol/alias"
    for tok in re.split(r"[\s/,]+", t):                      # e.g. 'Phospho-AKT1 (Ser473)' -> AKT1
        k = nm(re.sub(r"^(phospho|anti|human|mouse|rat)-?", "", tok, flags=re.I))
        if k in SYM and len(k) >= 3: return SYM[k], "official symbol in title"   # single words only when they are official symbols (synonyms such as 'P450' are ambiguous)
    return "", "unmapped"
R[["target_gene", "map_how"]] = [target(x) for x in R.product_title]
P = R.drop_duplicates(["vendor", "catalog_number"]).copy()
mp = P[P.target_gene != ""]; mp = mp.assign(cls=mp.target_gene.map(cls), mw=mp.target_gene.map(mwg))
base_high = float((df.audit_priority.astype(str).str.lower() == "high").mean())
genes = mp.drop_duplicates("target_gene")
bt = binomtest(int((genes.cls == "high").sum()), len(genes), base_high)
RESULT["B"] = dict(n_images=len(R), n_products=len(P), n_vendors=int(P.vendor.nunique()), pct_products_target_mapped=100 * len(mp) / len(P), n_distinct_target_genes=int(mp.target_gene.nunique()),
                   pct_products_high=100 * float((mp.cls == "high").mean()), pct_distinct_targets_high=100 * float((genes.cls == "high").mean()), base_rate_high_proteome=100 * base_high,
                   P_binom_distinct_targets_vs_base=float(bt.pvalue), median_target_mw=float(genes.mw.median()), median_mw_proteome=float(df.mw_kda.median()),
                   top_targets=mp.target_gene.value_counts().head(15).to_dict(), products_by_vendor=P.vendor.value_counts().to_dict())
mp[["vendor", "catalog_number", "product_title", "target_gene", "map_how", "cls", "mw"]].to_csv(out / "B_vendor_image_products_with_targets.tsv", sep="\t", index=False)
# overlap with knockout-tested antibodies (same supplier family + catalogue number)
og2 = pd.read_csv(AM / "oga/oga_antibodies_flat.tsv", sep="\t"); og2 = og2[og2.oga_support_WB != "not_tested"].copy(); og2["c"] = og2.antibody_name.map(ncat)
P["c"] = P.catalog_number.map(ncat); hit = og2[og2.c.isin(set(P.c))]
tab = [[int((hit.oga_support_WB == "supportive").sum()), int((hit.oga_support_WB != "supportive").sum())],
       [int((og2[~og2.c.isin(set(P.c))].oga_support_WB == "supportive").sum()), int((og2[~og2.c.isin(set(P.c))].oga_support_WB != "supportive").sum())]]
RESULT["B_overlap_with_YCharOS"] = dict(n_tested_antibodies_with_problem_image=len(hit), calls=hit.oga_support_WB.value_counts().to_dict(),
                                        pct_supportive_with_problem_image=100 * tab[0][0] / max(sum(tab[0]), 1), pct_supportive_other=100 * tab[1][0] / sum(tab[1]),
                                        fisher_P=float(fisher_exact(tab)[1]),
                                        odds_ratio=float((tab[0][0] * tab[1][1]) / (tab[0][1] * tab[1][0])),
                                        or_ci95=[float(np.exp(np.log((tab[0][0] * tab[1][1]) / (tab[0][1] * tab[1][0])) + s * 1.96 * np.sqrt(sum(1 / x for r in tab for x in r)))) for s in (-1, 1)],
                                        top_supplier_share=hit.supplier.value_counts(normalize=True).head(1).to_dict())
hit[["gene", "antibody_name", "supplier", "oga_support_WB", "report_doi"]].to_csv(out / "B_problem_image_antibodies_tested_by_YCharOS.tsv", sep="\t", index=False)
(out / "results.json").write_text(json.dumps(RESULT, indent=1, default=float))
print(json.dumps(RESULT, indent=1, default=float)[:6000])
