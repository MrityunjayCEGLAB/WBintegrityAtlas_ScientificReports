"""Step 18: simulated editorial screening with public data only.

Documented problem claims are replayed through a fixed, pre-specified audit protocol, and what the tool would have told an editor is
scored against base rates in unselected claims. Two public case sets:

 A. 'Impossible protein' claims (S. David, preprint, Zenodo 10.5281/zenodo.23498482, CC BY 4.0): 230 published western blots of a protein in a
    cell line that genetically cannot express it (10 proteins, 20 cell lines).
    Editor input = (claimed protein, cell line). Checks, in the order an editor would run them:
      A1 molecular-weight flag  : claimed protein lies in a high-priority neighbourhood (the submitted atlas flag).
      A2 sample-expression check: claimed gene's RNA level in that cell line (Human Protein Atlas cell-line RNA, nTPM) below a threshold.
    Base rate = the same check applied to the same 10 proteins in every other HPA cell line (claims not known to be wrong).
    Reported: sensitivity on the 230 claims, flag rate in unselected (protein, cell line) combinations, and their ratio (positive likelihood
    ratio, assuming unselected combinations are mostly correct claims; an upper bound on specificity errors because some lines are deficient).

 B. Documented relabelling pairs (ORI findings and journal notices; inputs/public_cases/curated_pairs.tsv via steps 13/16).
    Editor input = claimed protein X. Tool output = a ranked candidate list from the leave-one-document-out source-ranking model (step 16).
    Reported: workload curve = fraction of pairs whose documented source is within the top-k candidates, k = 1..200, vs mass-only and random.

Outputs: results/18_editorial_simulation/
"""
import sys, zipfile, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import mannwhitneyu
out = RES / "18_editorial_simulation"; out.mkdir(parents=True, exist_ok=True); INP = REV / "inputs"

# A. impossible-protein claims
claims = pd.read_excel(INP / "impossible_proteins/supplementary_file_1.xlsx", sheet_name="List of Erroneous Claims")
PM = {"VHL": "VHL", "STK11": "STK11", "STAT3": "STAT3", "PTEN": "PTEN", "ATG5": "ATG5", "BAX": "BAX", "caspase-3": "CASP3", "p16-INK4a": "CDKN2A", "p53": "TP53", "E-cadherin": "CDH1"}
HPA = {"Jurkat": "JURKAT"}
claims["gene"] = claims.protein.map(PM); claims["hpa_line"] = claims.cell_line.map(lambda x: HPA.get(x, x))
atlas_all = load_atlas("human"); atlas = atlas_all.assign(g=atlas_all.gene_primary.fillna("").str.upper()).drop_duplicates("g")
prio = dict(zip(atlas.g, atlas.audit_priority)); base_high = float((atlas_all.audit_priority == "high").mean())
with zipfile.ZipFile(INP / "hpa_rna_celline.tsv.zip") as z: cl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
cl = cl[cl["Gene name"].isin(set(PM.values()))]
M = cl.pivot_table(index="Cell line", columns="Gene name", values="nTPM", aggfunc="max")
missing = sorted(set(claims.hpa_line) - set(M.index)); assert not missing, missing
claims["nTPM"] = [M.at[l, g] for l, g in zip(claims.hpa_line, claims.gene)]
claims["mw_flag_high"] = claims.gene.map(prio).eq("high")
claimed_pairs = set(zip(claims.hpa_line, claims.gene))
def unselected(g): return M.loc[[l for l in M.index if (l, g) not in claimed_pairs], g].dropna()
rowsA = []
sensA1 = float(claims.mw_flag_high.mean())
rowsA.append(dict(check="A1 MW flag (high-priority neighbourhood)", sensitivity_on_230_claims=sensA1, flag_rate_unselected_claims=base_high, LR_plus=sensA1 / base_high,
                  n_claims_flagged=int(claims.mw_flag_high.sum()), note="base = share of all human proteins in high-priority neighbourhoods; within a protein the flag does not depend on the cell line"))
for t in [0.5, 1, 2, 5, 10]:
    sens = float((claims.nTPM < t).mean())
    br = {g: float((unselected(g) < t).mean()) for g in PM.values()}
    base = float(np.mean([br[g] for g in claims.gene]))      # weighted to the claim mix of proteins
    rowsA.append(dict(check=f"A2 expression nTPM < {t}", sensitivity_on_230_claims=sens, flag_rate_unselected_claims=base, LR_plus=sens / base if base > 0 else np.inf,
                      n_claims_flagged=int((claims.nTPM < t).sum()), note="base = same proteins in all other HPA cell lines, weighted to the claim mix"))
A = pd.DataFrame(rowsA); A.to_csv(out / "A_impossible_proteins_checks.tsv", sep="\t", index=False)
per = claims.groupby(["protein", "cell_line"]).agg(gene=("gene", "first"), n_claims=("doi", "size"), nTPM=("nTPM", "first"), mw_flag_high=("mw_flag_high", "first")).reset_index()
per["pct_other_lines_below_1nTPM"] = [100 * float((unselected(g) < 1).mean()) for g in per.gene]
per["nTPM_percentile_among_other_lines"] = [100 * float((unselected(g) < v).mean()) for g, v in zip(per.gene, per.nTPM)]
per.to_csv(out / "A_per_protein_cell_line.tsv", sep="\t", index=False)
aucs = []
for g in sorted(set(claims.gene)):
    pos = claims.loc[claims.gene == g, "nTPM"].to_numpy(); neg = unselected(g).to_numpy()
    u = mannwhitneyu(-pos, -neg).statistic / (len(pos) * len(neg)); aucs.append(dict(gene=g, n_claims=len(pos), n_other_lines=len(neg), AUC_low_expression=float(u)))
pos_all = np.concatenate([claims.loc[claims.gene == g, "nTPM"].rank(pct=True).to_numpy() * 0 for g in []]) if False else None
resA = dict(n_claims=len(claims), n_hpa_lines=int(len(M)), checks=A.to_dict("records"), auc_by_gene=aucs,
            pooled_auc_claim_weighted=float(np.average([a["AUC_low_expression"] for a in aucs], weights=[a["n_claims"] for a in aucs])))
pd.DataFrame(aucs).to_csv(out / "A_auc_by_gene.tsv", sep="\t", index=False)

# B. relabelling pairs: workload curve
rk = RES / "16_source_ranking/per_pair_rank_leave_one_document_out.tsv"; resB = []
if rk.exists():
    R = pd.read_csv(rk, sep="\t"); ks = [1, 5, 10, 20, 50, 100, 200]
    W = pd.DataFrame([dict(model=m, n_pairs=len(d), **{f"top{k}": float((d["rank"] <= k).mean()) for k in ks}) for m, d in R.groupby("model")])
    n = int(R.n_candidates.max()); W.loc[len(W)] = dict(model="random_expectation", n_pairs=int(W.n_pairs.max()), **{f"top{k}": k / n for k in ks})
    W.to_csv(out / "B_relabel_workload_curve.tsv", sep="\t", index=False); resB = W.to_dict("records")
(out / "editorial_simulation_results.json").write_text(json.dumps(dict(A=resA, B=resB), indent=1, default=float))
pd.set_option("display.width", 250); print(A.round(3).to_string()); print(per.round(1).to_string()); print(pd.DataFrame(aucs).round(3).to_string(), resA["pooled_auc_claim_weighted"])
if resB: print(pd.DataFrame(resB).round(3).to_string())
