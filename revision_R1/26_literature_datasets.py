"""Step 26: figures recomputed from published supplementary data (downloaded to inputs/literature/; see SOURCES.md).
 A. PUMBA authors' own per-protein table (bioRxiv Supplementary Table ST2; median over cell lines of the highest-peak mass) versus our re-processing of
    PRIDE PXD026750 (inputs/observed_mw/derived/pumba_apparent_mw.tsv), to test whether our processing reproduces the published values.
 B. Edfors et al. 2018 (Nat Commun 9:4130; HPA): per-antibody 'capture MS' verdict (Supplementary Data 6: whether the WB band agrees with the gel-slice MS
    migration of the target) by theoretical mass of the target (Supplementary Data 8; antibody -> gene from Supplementary Data 1).
 C. Kroon et al. 2022 (PLoS Biol 20:e3001783; OSF data): fraction of published western-blot papers that label molecular weights at all.
Outputs: results/26_literature_datasets/
"""
import sys, json, statistics; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from scipy.stats import spearmanr
import openpyxl
L = REV / "inputs/literature"; out = RES / "26_literature_datasets"; out.mkdir(parents=True, exist_ok=True); RESULT = {}

# A. PUMBA ST2 against our re-processing
wb = openpyxl.load_workbook(L / "mylonas2023_pumba/biorxiv_supplementary_tables/Supplementary_Table_ST2.xlsx", read_only=True, data_only=True)
it = (wb["Supplementary_Table_ST2"] if "Supplementary_Table_ST2" in wb.sheetnames else wb.worksheets[0]).iter_rows(values_only=True); hdr = list(next(it))
iac = [i for i, h in enumerate(hdr) if h in ("Protein.AC", "Protein AC", "protein.ac", "Majority.protein.IDs", "Protein.ID", "protein.id", "id")][0]
icl = [hdr.index(c + ".highest.peak.mass") for c in ["U2OS", "HCT", "HeLa", "K562", "HEK293"]]
st2 = {}
for r in it:
    v = [r[i] for i in icl if isinstance(r[i], (int, float))]
    if r[iac] and v: st2[str(r[iac]).split(";")[0]] = statistics.median(v)
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[pu.organism == "human"]
pu["st2"] = pu.accession.map(st2); a = pu[pu.st2.notna()]; ar = a[(a.n_runs >= 3) & (a.log10_sd <= 0.05)]
ratio = a.apparent_mw_kda_median / a.st2; rr = ar.apparent_mw_kda_median / ar.st2
RESULT["A"] = dict(n_st2=len(st2), n_shared=len(a), spearman=float(spearmanr(a.apparent_mw_kda_median, a.st2)[0]), median_ratio=float(ratio.median()),
                   pct_within5=100 * float((abs(ratio - 1) <= 0.05).mean()), pct_within10=100 * float((abs(ratio - 1) <= 0.10).mean()),
                   n_shared_reproducible=len(ar), spearman_reproducible=float(spearmanr(ar.apparent_mw_kda_median, ar.st2)[0]), pct_within10_reproducible=100 * float((abs(rr - 1) <= 0.10).mean()))

# B. Edfors et al.: capture-MS verdict by target mass
def sheet(f, header_first):
    rows = list(openpyxl.load_workbook(L / "edfors2018_natcommun" / f, read_only=True, data_only=True).worksheets[0].iter_rows(values_only=True))
    k = next(i for i, r in enumerate(rows) if r and r[0] == header_first); return pd.DataFrame(rows[k + 1:], columns=rows[k]).dropna(how="all")
s1 = sheet("41467_2018_6642_MOESM4_ESM.xlsx", "Antibody ID"); s6 = sheet("41467_2018_6642_MOESM9_ESM.xlsx", "Antibody ID"); s8 = sheet("41467_2018_6642_MOESM11_ESM.xlsx", "Gene name")
m = s6.merge(s1[["Antibody ID", "Gene"]], on="Antibody ID").merge(s8[["Gene name", "Mw (kDa)"]].drop_duplicates("Gene name"), left_on="Gene", right_on="Gene name", how="left")
m["cap"] = m["Capture MS"].astype(str).str.strip(); m = m[m.cap.isin(["Enhanced", "Uncertain"]) & m["Mw (kDa)"].notna()].copy()
m["mwbin"] = pd.cut(m["Mw (kDa)"].astype(float), [0, 30, 50, 70, 100, 1e9], right=False, labels=["<30", "30-50", "50-70", "70-100", ">=100"])
B = m.groupby("mwbin", observed=True).apply(lambda g: pd.Series(dict(n=len(g), n_uncertain=int((g.cap == "Uncertain").sum()), pct_uncertain=100 * float((g.cap == "Uncertain").mean())))).reset_index()
B.to_csv(out / "B_edfors_capture_ms_uncertain_by_mass.tsv", sep="\t", index=False)
RESULT["B"] = dict(n_antibodies=len(m), n_enhanced=int((m.cap == "Enhanced").sum()), n_uncertain=int((m.cap == "Uncertain").sum()), by_mass=B.set_index("mwbin").to_dict("index"),
                   quote="we consider the capture MS validation the weakest of the validation pillars described here, due to the fact that many proteins are migrating to the same region of the Western blot gel. "
                         "The capture MS validation is even more unreliable for mid-sized proteins of molecular weight between 30 and 70 kDa")

# C. Kroon et al.: molecular-weight labels and markers in published blots
k = pd.read_csv(L / "kroon2022_plosbiol/osf_data_Images.csv"); k = k[k.Include_Img == 1]
RESULT["C"] = dict(n_papers=len(k), no_mw_label_any_blot=int((k.MWL == 0).sum()), pct_no_mw_label=100 * float((k.MWL == 0).mean()), mw_label_all_blots=int((k.MWL == 2).sum()),
                   pct_mw_label_all=100 * float((k.MWL == 2).mean()), marker_visible_some_or_all=int((k.MWM > 0).sum()), pct_marker_visible=100 * float((k.MWM > 0).mean()),
                   all_blots_cropped=int((k.Cut == 2).sum()), pct_all_cropped=100 * float((k.Cut == 2).mean()))
(out / "results.json").write_text(json.dumps(RESULT, indent=1, default=float)); print(json.dumps(RESULT, indent=1, default=float))
