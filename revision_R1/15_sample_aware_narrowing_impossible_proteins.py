"""Step 15: sample-aware, abundance-weighted candidate model applied to the 230 'impossible protein' claims (S. David, Zenodo 10.5281/zenodo.23498482, CC-BY 4.0).

Each claim is a protein shown by western blot in a cell line that cannot express it, so the band cannot be that protein (reagent non-specificity,
contamination or an identity error). For each claim the proteins that the cell line does express near the claimed mass are listed, with a Gaussian
MW compatibility weighted by expression (HPA nTPM).
Outputs: results/15_impossible_proteins/"""
import sys, zipfile; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
import warnings; warnings.filterwarnings("ignore")
out = RES / "15_impossible_proteins"; out.mkdir(parents=True, exist_ok=True); INP = REV / "inputs"; rng = np.random.default_rng(15)
claims = pd.read_excel(INP / "impossible_proteins/supplementary_file_1.xlsx", sheet_name="List of Erroneous Claims")
PM = {"VHL": ("VHL", "P40337"), "STK11": ("STK11", "Q15831"), "STAT3": ("STAT3", "P40763"), "PTEN": ("PTEN", "P60484"), "ATG5": ("ATG5", "Q9H1Y0"), "BAX": ("BAX", "Q07812"), "caspase-3": ("CASP3", "P42574"), "p16-INK4a": ("CDKN2A", "P42771"), "p53": ("TP53", "P04637"), "E-cadherin": ("CDH1", "P12830")}
print(claims.protein.value_counts().to_dict(), claims.cell_line.nunique())
HPA = {"786-O": "786-O", "A-172": "A-172", "A-375": "A-375", "A-549": "A-549", "BT-549": "BT-549", "BxPC-3": "BxPC-3", "DU145": "DU145", "HCC1937": "HCC1937", "Jurkat": "JURKAT", "LNCaP": "LNCaP", "MCF-10A": "MCF-10A", "MCF-7": "MCF-7", "MDA-MB-231": "MDA-MB-231", "MDA-MB-468": "MDA-MB-468", "MG-63": "MG-63", "PANC-1": "PANC-1", "PC-3": "PC-3", "SK-BR-3": "SK-BR-3", "SK-OV-3": "SK-OV-3", "T98G": "T98G"}
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper(); df = df.drop_duplicates("g").reset_index(drop=True); mw = df.mw_kda.to_numpy(float); idx = {g: i for i, g in enumerate(df.g)}
with zipfile.ZipFile(INP / "hpa_rna_celline.tsv.zip") as z: cl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
cl["g"] = cl["Gene name"].str.upper()
def kern(q, m, s=1.0): return np.exp(-0.5 * ((m - q) / s) ** 2) * (np.abs(m - q) <= 4 * s)
def ecn_w(q, m, w):
    """Weighted effective candidate number at mass q: exp(Shannon entropy) of the kernel-times-weight distribution."""
    k = kern(q, m) * w; t = k.sum()
    if t <= 0: return 0.0
    p = k[k > 0] / t; return float(np.exp(-(p * np.log(p)).sum()))
rows, share = [], []
ordr = np.argsort(mw); 
for line, sub in claims.groupby("cell_line"):
    c = cl[cl["Cell line"] == HPA.get(line, line)]
    ab = pd.Series(0.0, index=df.index); a = c.groupby("g").nTPM.max(); ab[[idx[g] for g in a.index if g in idx]] = a[[g for g in a.index if g in idx]].to_numpy()
    deficient = {PM[p][0] for p in claims[claims.cell_line == line].protein.unique() if p in PM}
    for g in deficient: ab[idx[g]] = 0.0            # the deficient protein is absent by definition
    expr = (ab >= 1).to_numpy(float); a_ = ab.to_numpy(float)
    # reference distribution: abundance-weighted ECN at the mass of every expressed protein in this cell line
    ref_pos = np.where(expr > 0)[0]; ref = np.array([ecn_w(mw[i], mw, a_) for i in rng.choice(ref_pos, min(1500, len(ref_pos)), replace=False)])
    for _, r in sub.iterrows():
        g, acc = PM[r.protein]; i = idx[g]; q = mw[i]; win = np.abs(mw - q) <= 1.5; top = df.loc[win & (a_ > 0)].assign(ab=a_[win & (a_ > 0)]).sort_values("ab", ascending=False).head(4)
        rows.append(dict(doi=r.doi, year=r.year, cell_line=line, protein=r.protein, gene=g, mw_kda=q, bin_priority=df.audit_priority[i], ECN_all_proteome=float(ecn_at([q], mw, 1.0)[0]), ECN_expressed_unweighted=float(ecn_w(q, mw, expr)), ECN_abundance_weighted=float(ecn_w(q, mw, a_)),
                         pct_rank_of_ECNabund_in_cellline=float((ref < ecn_w(q, mw, a_)).mean()), top_abundant_candidates="; ".join(f"{x.g}({x.mw_kda:.1f}kDa,{x.ab:.0f}nTPM)" for x in top.itertuples())))
    share.append(dict(cell_line=line, n_expressed=int(expr.sum()), median_ECN_abund_at_expressed_proteins=float(np.median(ref)), pct_expressed_proteins_ECNabund_ge_10=100 * float((ref >= 10).mean()), pct_ge_20=100 * float((ref >= 20).mean()), pct_ge_50=100 * float((ref >= 50).mean())))
R = pd.DataFrame(rows); R.to_csv(out / "claims_with_sample_aware_candidates.tsv", sep="\t", index=False); S = pd.DataFrame(share); S.to_csv(out / "cell_line_narrowed_flag_shares.tsv", sep="\t", index=False)
summ = R.groupby("protein").agg(n_claims=("doi", "size"), mw=("mw_kda", "first"), atlas_priority=("bin_priority", "first"), ECN_all=("ECN_all_proteome", "first"), ECN_expr_median=("ECN_expressed_unweighted", "median"), ECN_abund_median=("ECN_abundance_weighted", "median")).reset_index()
summ.to_csv(out / "claims_by_protein.tsv", sep="\t", index=False); pd.set_option("display.width", 250)
print(summ.round(1).to_string()); print(S.round(1).to_string()); print("claims", len(R), "in high-priority bins:", int((R.bin_priority == "high").sum()), "| median ECN all/expr/abund:", R.ECN_all_proteome.median(), R.ECN_expressed_unweighted.median(), R.ECN_abundance_weighted.median(), "| median pct rank", R.pct_rank_of_ECNabund_in_cellline.median())
