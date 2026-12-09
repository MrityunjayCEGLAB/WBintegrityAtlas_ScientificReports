"""Step 52b: other antibody-specificity datasets: PCRP/HuProt, AbMiner (NCI) and the CPTC antibody portal.

PCRP: Venkataraman et al. 2018 Nat Methods 15:330 (doi:10.1038/nmeth.4632); supplementary tables from the Nature ESM server
      (inputs/pcrp/raw/41592_2018_BFnmeth4632_MOESM*_ESM.xlsx; MOESM(n+2) = Supplementary Table n).
  * Supp. Table 6 (MOESM8): top-ranked HuProt binders (native and denatured arrays) of 7 commercial antibodies to 5 TFs.
    Question: are off-target binders closer in mass to the intended target than mass-matched random proteins?
  * Supp. Table 8 (MOESM10): 2,317 HuProt-passing PCRP mAbs with immunoblot (WB) calls -> per-protein counts.
  * Supp. Table 17 (MOESM19): IB+ / IB- mAbs vs denatured-HuProt specificity.
AbMiner: Major et al. 2006 BMC Bioinformatics 7:192 (doi:10.1186/1471-2105-7-192); NCI Discover web resource (now offline);
         archived 'Browse all antibodies' table (Wayback Machine snapshot 2016-12-16) -> per-antibody WB band result in an NCI-60 lysate pool.
CPTC: antibodies.cancer.gov browse table is served by a scripted POST endpoint; not harvested (see SOURCES.md). UniProt CPTC cross-references
      (step 41) are used as a catalogue flag only.
Outputs: results/52_antibody_validation_datasets/{pcrp_*,abminer_*}.tsv, summary_pcrp_abminer_cptc.json"""
import sys, json, re, warnings; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
from scipy import stats
from common import load_atlas, REV, RES
OUT = RES / "52_antibody_validation_datasets"; OUT.mkdir(parents=True, exist_ok=True)
PR = REV / "inputs/pcrp/raw"; AR = REV / "inputs/abminer/raw"
atl = load_atlas("human")[["accession", "gene_primary", "mw_kda", "audit_priority", "mw_effective_candidate_number"]]
app = pd.read_csv(RES / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")[["accession", "apparent_kda"]]
atl = atl.merge(app, on="accession", how="left")
acc2mw = dict(zip(atl.accession, atl.mw_kda)); acc2gel = dict(zip(atl.accession, atl.apparent_kda))
sym2acc = {}
for a, g in zip(atl.accession, atl.gene_primary.fillna("")):
    if g: sym2acc.setdefault(g.upper(), a)
gi = pd.read_csv(REV / "inputs/ncbi_gene/Homo_sapiens.gene_info.gz", sep="\t", usecols=["Symbol", "Synonyms"], dtype=str)
for s, syn in zip(gi.Symbol.str.upper(), gi.Synonyms.fillna("-")):
    for x in syn.split("|"):
        if x != "-" and x.upper() not in sym2acc and s in sym2acc: sym2acc[x.upper()] = sym2acc[s]
mw_sorted = np.sort(atl.mw_kda.to_numpy()); gel_sorted = np.sort(atl.apparent_kda.dropna().to_numpy())
def frac_within(m, tol, arr=mw_sorted):  # share of the proteome within +-tol of mass m (approximately excluding the protein itself)
    return (np.searchsorted(arr, m * (1 + tol), "right") - np.searchsorted(arr, m * (1 - tol), "left") - 1) / (len(arr) - 1)
S = {}

# PCRP Supp. Table 6: off-target binders of commercial antibodies
t6 = pd.read_excel(PR / "41592_2018_BFnmeth4632_MOESM8_ESM.xlsx", header=3); t6.columns = [str(c).strip() for c in t6.columns]
t6 = t6[(t6["HuProt Rank"].astype(str) != "HuProt Rank") & t6["Intended target"].notna()].copy()          # drop repeated header rows
t6["hrank"] = pd.to_numeric(t6["HuProt Rank"], errors="coerce")
t6["binder_acc"] = t6.Name.astype(str).str.upper().map(sym2acc); t6["target_acc"] = t6["Intended target"].astype(str).str.upper().map(sym2acc)
t6["binder_mw"] = t6.binder_acc.map(acc2mw); t6["target_mw"] = t6.target_acc.map(acc2mw)
t6["binder_gel"] = t6.binder_acc.map(acc2gel); t6["target_gel"] = t6.target_acc.map(acc2gel)
t6["is_target"] = t6.binder_acc == t6.target_acc
t6["ratio_theo"] = t6.binder_mw / t6.target_mw; t6["ratio_gel"] = t6.binder_gel / t6.target_gel
t6["construct_ratio"] = pd.to_numeric(t6["Predicted Molecular weight (KDa)"], errors="coerce")  # tagged ORF mass used in over-expression
t6.to_csv(OUT / "pcrp_supp_table6_offtargets.tsv", sep="\t", index=False)
off = t6[~t6.is_target & t6.hrank.notna() & t6.ratio_theo.notna()].copy()     # top-10 off-target binders (ranked)
off = off.sort_values("hrank").drop_duplicates(["Commercial source", "Intended target", "binder_acc"])  # one entry per antibody x off-target protein (the arrays carry duplicate spots and isoforms; native and denatured merged)
res6 = dict(panels=int(t6.groupby(["Commercial source", "Intended target", "HuProt Condition"]).ngroups),
            antibodies=int(t6.groupby(["Commercial source", "Intended target"]).ngroups), targets=sorted(t6["Intended target"].unique().tolist()),
            n_ranked_offtarget_hits=int(len(off)), n_distinct_offtarget_proteins=int(off.binder_acc.nunique()),
            intended_target_rank=t6[t6.is_target].groupby(["Commercial source", "Intended target", "HuProt Condition"])["HuProt Rank"].first().astype(str).to_dict(),
            authors_note_similar_mw=int((t6.Notes.astype(str).str.contains("similar to intended", case=False)).sum()),
            authors_note_similar_mw_proteins=sorted(set(t6.loc[t6.Notes.astype(str).str.contains("similar to intended", case=False), "Name"].astype(str))),
            authors_note_meaning=("Off-target binders not followed up by IB because the predicted mass of the expressed (tagged, sometimes partial) ORF construct "
                                  "was similar to that of the intended target (Supp. Table 6 'Notes'); the construct masses are in column 'Predicted Molecular weight (KDa)'."))
res6["intended_target_rank"] = {" / ".join(k): v for k, v in res6["intended_target_rank"].items()}
for tol in (0.10, 0.20):
    obs = (np.abs(off.ratio_theo - 1) <= tol); exp = off.target_mw.map(lambda m: frac_within(m, tol))
    k, n, p_exp = int(obs.sum()), len(off), float(exp.mean())
    res6[f"within{int(tol*100)}_theoretical"] = dict(observed=k, n=n, pct=round(100 * k / n, 1), expected_pct_mass_matched=round(100 * p_exp, 1),
                                                    ratio_obs_exp=round(k / (n * p_exp), 2),
                                                    poisson_binomial_p_greater=float(stats.binomtest(k, n, p_exp, alternative="greater").pvalue))
    og = off.dropna(subset=["ratio_gel"]); obs_g = (np.abs(og.ratio_gel - 1) <= tol); exp_g = og.target_gel.map(lambda m: frac_within(m, tol, gel_sorted))
    res6[f"within{int(tol*100)}_gel"] = dict(observed=int(obs_g.sum()), n=int(len(og)), expected_pct=round(100 * float(exp_g.mean()), 1),
                                             p_greater=float(stats.binomtest(int(obs_g.sum()), len(og), float(exp_g.mean()), alternative="greater").pvalue))
res6["examples_offtargets_within10"] = off[np.abs(off.ratio_theo - 1) <= 0.10][["Commercial source", "Intended target", "HuProt Condition", "HuProt Rank", "Name",
                                                                               "binder_mw", "target_mw", "Notes", "Validated by IP/IB"]].round(1).astype(str).to_dict("records")
S["pcrp_table6_commercial_offtargets"] = res6

# PCRP Supp. Table 8: PCRP mAbs with immunoblot calls
t8 = pd.read_excel(PR / "41592_2018_BFnmeth4632_MOESM10_ESM.xlsx", header=2); t8.columns = [str(c).strip() for c in t8.columns]
t8 = t8[t8.name.astype(str) != "name"]
t8["accession"] = t8.uniprot.where(t8.uniprot.isin(acc2mw.keys()), t8["Gene Name"].astype(str).str.upper().map(sym2acc))
t8["WB"] = t8.WB.astype(str); t8["IP"] = t8.IP.astype(str)
t8.to_csv(OUT / "pcrp_supp_table8_mabs.tsv", sep="\t", index=False)
pp = t8.groupby("accession").agg(pcrp_mabs_huprot_pass=("name", "nunique"), pcrp_mabs_wb_pass=("WB", lambda s: int((s == "True").sum())),
                                 pcrp_mabs_wb_fail=("WB", lambda s: int((s == "False").sum())), pcrp_mabs_ip_pass=("IP", lambda s: int((s == "True").sum())))
pp.reset_index().to_csv(OUT / "pcrp_per_protein_counts.tsv", sep="\t", index=False)
S["pcrp_table8_mabs"] = dict(mabs=int(len(t8)), targets=int(t8.uniprot.nunique()), mapped_to_atlas=int(t8.accession.nunique()),
                             wb_calls=t8.WB.value_counts().to_dict(), ip_calls=t8.IP.value_counts().to_dict(),
                             proteins_with_wb_pass_mab=int((pp.pcrp_mabs_wb_pass > 0).sum()),
                             wb_pass_rate_of_tested=round(100 * float((t8.WB == "True").sum() / t8.WB.isin(["True", "False"]).sum()), 1),
                             note="Off-target identities for PCRP mAbs are not in the supplement (only z- and S-scores); see SOURCES.md.")
# S-score (gap between top and second HuProt z-score) by WB outcome: is IB success associated with array specificity?
t8["S"] = pd.to_numeric(t8["S Score"], errors="coerce")
a, b = t8.loc[t8.WB == "True", "S"].dropna(), t8.loc[t8.WB == "False", "S"].dropna()
S["pcrp_table8_mabs"]["S_score_median_wb_pass_vs_fail"] = [round(float(a.median()), 2), round(float(b.median()), 2), float(stats.mannwhitneyu(a, b).pvalue)]
t17 = pd.read_excel(PR / "41592_2018_BFnmeth4632_MOESM19_ESM.xlsx", header=None)
S["pcrp_table17_IB_vs_denatured_huprot"] = dict(IBpos_pass=int(t17.iloc[5, 1]), IBpos_total=int(t17.iloc[5, 3]), IBneg_pass=int(t17.iloc[6, 1]), IBneg_total=int(t17.iloc[6, 3]),
                                               fisher_p=float(stats.fisher_exact([[int(t17.iloc[5, 1]), int(t17.iloc[5, 2])], [int(t17.iloc[6, 1]), int(t17.iloc[6, 2])]])[1]))

# AbMiner (archived 2016 table)
ab = pd.read_html(AR / "browseAllAntibodies_2016.html")
ab = [t for t in ab if "Band Results" in t.columns][0].copy()
ab["genes"] = ab["Gene(s)"].fillna("").astype(str).str.split(r",\s*")
ab["n_genes"] = ab.genes.map(lambda g: len([x for x in g if x]))
ab["accession"] = ab.genes.map(lambda g: sym2acc.get(g[0].upper()) if len(g) == 1 and g[0] else None)
ab["mw_vendor"] = pd.to_numeric(ab["MW(kDa)"], errors="coerce"); ab["mw_uniprot"] = ab.accession.map(acc2mw); ab["mw_gel"] = ab.accession.map(acc2gel)
ab = ab.merge(atl[["accession", "audit_priority", "mw_effective_candidate_number"]], on="accession", how="left")
ab.drop(columns=["genes"]).to_csv(OUT / "abminer_antibodies_2016.tsv", sep="\t", index=False)
band = ab["Band Results"].fillna("missing")
r = dict(antibodies=int(len(ab)), single_gene_mapped=int(ab.accession.notna().sum()), proteins=int(ab.accession.nunique()),
         band_results=band.value_counts().to_dict(), validation_status=ab["Validation Status"].value_counts().to_dict(),
         validation_years=sorted({str(x)[-2:] for x in ab["Validation Date"].dropna()}))
m = ab.dropna(subset=["mw_vendor", "mw_uniprot"]); m = m[m.mw_vendor > 0]
r["vendor_mw_vs_uniprot"] = dict(n=int(len(m)), within10_pct=round(100 * float((np.abs(m.mw_vendor / m.mw_uniprot - 1) <= .1).mean()), 1),
                                 within20_pct=round(100 * float((np.abs(m.mw_vendor / m.mw_uniprot - 1) <= .2).mean()), 1),
                                 vs_gel_within10_pct=round(100 * float((np.abs(m.mw_vendor / m.mw_gel - 1) <= .1).mean()), 1),
                                 vs_gel_within20_pct=round(100 * float((np.abs(m.mw_vendor / m.mw_gel - 1) <= .2).mean()), 1),
                                 note="AbMiner MW is the vendor's stated MW ('confirmed by Western blotting'), not a measured band position.")
# multiple bands vs crowding
mm = ab[ab.accession.notna() & band.isin(["Single", "Multiple", "Multiple w/ Target"])].copy(); mm["multi"] = mm["Band Results"].ne("Single").astype(int)
if len(mm) > 20:
    a, b = mm.loc[mm.multi == 1, "mw_effective_candidate_number"], mm.loc[mm.multi == 0, "mw_effective_candidate_number"]
    r["multiple_bands_vs_ECN"] = dict(n_single=int(len(b)), n_multiple=int(len(a)), median_ecn_multiple=round(float(a.median()), 1), median_ecn_single=round(float(b.median()), 1),
                                      mannwhitney_p=float(stats.mannwhitneyu(a, b).pvalue),
                                      pct_multiple_by_priority={k: dict(n=int(len(g)), pct=round(100 * g.multi.mean(), 1)) for k, g in mm.groupby("audit_priority")})
apc = ab[ab.accession.notna()].groupby("accession").agg(abminer_antibodies=("Antibody", "size"),
                                                         abminer_single_band=("Band Results", lambda s: int((s == "Single").sum())))
apc.reset_index().to_csv(OUT / "abminer_per_protein_counts.tsv", sep="\t", index=False)
r["proteins_with_single_band_antibody"] = int((apc.abminer_single_band > 0).sum())
S["abminer"] = r

# CPTC: catalogue flag from UniProt cross-references; portal figures recorded by hand
ab_avail = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")
S["cptc"] = dict(proteins_with_uniprot_cptc_xref=int((ab_avail.cptc > 0).sum()),
                 portal_stats_2026_09="986 antibodies, 611 antigen targets (DCTD Antibody Characterization Program page, updated 1 Sep 2026)",
                 wb_categories_on_portal=["Western Blot - Tissue or Cell Lysate", "Western Blot - Recombinant Protein or Peptide",
                                          "Western Blot - Over-expressed transient protein in cell lysate", "Western Blot - HPA - tissue or cell lysate"],
                 wb_call_values=["Positive", "Negative", "Presumed Positive (with additional bands)"],
                 obtained=False, reason="Browse table loads through a session/CSRF-token POST endpoint (JavaScript); automated harvesting was not attempted. "
                                        "Per-antibody observed band sizes are shown only as annotated images, not as a table.")
(OUT / "summary_pcrp_abminer_cptc.json").write_text(json.dumps(S, indent=1, default=str)); print(json.dumps(S, indent=1, default=str))
