"""Step 29: successive narrowing of the 67% 'high-priority' share of the mass-only flag by the additional checks.

An editor's input is a claim = (claimed protein, cell line [, band mass]).  A claim is 'flagged for a closer look' by successive layers:
  L0  theoretical-mass flag   : claimed protein in a high-priority neighbourhood of the released (theoretical) atlas            [released atlas]
  L1  gel-mass flag           : same on the apparent-mass atlas (step 28; PUMBA measured / predicted apparent mass)
  L1b gel-mass flag, ladder   : same on the marker-ladder-calibrated apparent scale (step 28 sensitivity)
  L2  sample check            : claimed protein's RNA in that cell line below 1 nTPM (Human Protein Atlas cell lines; step 18)
  L3  gel-mass flag AND sample check
  L4  claim model             : cross-validated implausibility score (step 19, leave-one-protein-out), top 10% of combinations flagged
  L4n neural expected-expression check (step 36; label-free: the documented claims are not used in training): observed RNA below 0.46 x the level predicted from the rest
      of the line's transcriptome (threshold flags 10% of reference claims); literature rate = publication-weighted share of all modelled gene x line pairs
Flag rates are given for three claim populations:
  documented : the 230 published 'impossible protein' claims (S. David, preprint) = sensitivity
  reference  : for mass-only layers the share of all human proteins flagged (the flag does not depend on the cell line; as step 18); for layers that use
               the sample check, the same 10 proteins in every other HPA cell line, weighted to the claim mix (as step 18; mostly correct claims)
  literature : every human protein x every HPA cell line, each protein weighted by its number of publications (gene2pubmed), a proxy for the claims
               editors actually receive (most blotted proteins are well studied and expressed in the lines used)
Outputs: results/29_narrowing_cascade/
"""
import sys, zipfile, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
out = RES / "29_narrowing_cascade"; out.mkdir(parents=True, exist_ok=True)
A = pd.read_csv(RES / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")
lad_bins = None
# classes on the ladder scale (recomputed with the same engine as step 28)
d = load_atlas("human").reset_index(drop=True); assert (d.accession.astype(str).to_numpy() == A.accession.astype(str).to_numpy()).all()
d2 = d.copy(); d2["mw_kda"] = A.apparent_ladder_kda.to_numpy(float); tL, _ = bin_table(d2); cmL = dict(zip(tL.bin, classify(score(tL))))
A["class_ladder"] = [cmL[int(np.floor(x / 2))] for x in d2.mw_kda]
A["g"] = A.gene_primary.fillna("").str.upper(); G = A.drop_duplicates("g").set_index("g")
hiT, hiA, hiL = (G.class_theoretical_atlas == "high"), (G.class_apparent_atlas == "high"), (G.class_ladder == "high")

with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z: R = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
R["g"] = R["Gene name"].astype(str).str.upper(); R = R[R.g.isin(G.index)]
M = R.pivot_table(index="g", columns="Cell line", values="nTPM", aggfunc="max")
pubs = pd.read_csv(RES / "16_source_ranking/gene_features_human.tsv", sep="\t").assign(g=lambda x: x.gene.astype(str).str.upper()).drop_duplicates("g").set_index("g").log_publications
pubs = np.expm1(pubs.reindex(M.index).fillna(0.0)).to_numpy()

claims = pd.read_csv(RES / "18_editorial_simulation/A_per_protein_cell_line.tsv", sep="\t")   # protein, cell_line, gene, n_claims, nTPM
HPA = {"Jurkat": "JURKAT"}; claims["line"] = claims.cell_line.map(lambda x: HPA.get(x, x))
w = claims.n_claims.to_numpy(float)
def doc_rate(flag): return float(np.sum(w * flag) / w.sum())
lowexp_doc = (claims.nTPM.to_numpy(float) < 1.0)
cg = claims.gene.str.upper()
claimed = set(zip(claims.line, cg))
def ref_rate(mw_flag_by_gene, use_expr):
    # same 10 proteins in all other lines, weighted to the claim mix (per-claim weights)
    vals = []
    for g, wt in zip(cg, w):
        other = M.loc[g, [l for l in M.columns if (l, g) not in claimed]].dropna().to_numpy()
        e = (other < 1.0) if use_expr else np.ones(len(other), bool)
        vals.append(float(np.mean(e & bool(mw_flag_by_gene.get(g, False)))) if use_expr or mw_flag_by_gene is not None else float(np.mean(e)))
    return float(np.average(vals, weights=w))
def ref_rate_expr_only():
    vals = [float(np.mean(M.loc[g, [l for l in M.columns if (l, g) not in claimed]].dropna().to_numpy() < 1.0)) for g in cg]
    return float(np.average(vals, weights=w))
low = (M.to_numpy() < 1.0); valid = ~np.isnan(M.to_numpy())
def lit_rate(mw_flag_series, use_expr):
    f = mw_flag_series.reindex(M.index).fillna(False).to_numpy(bool) if mw_flag_series is not None else np.ones(len(M), bool)
    per_gene = np.where(valid, (low if use_expr else np.ones_like(low)) & f[:, None], False).sum(1) / np.maximum(valid.sum(1), 1)
    return float(np.average(per_gene, weights=pubs)), float(np.mean(per_gene))
rows = []
SH = {"T": float((A.class_theoretical_atlas == "high").mean()), "A": float((A.class_apparent_atlas == "high").mean()), "L": float((A.class_ladder == "high").mean())}   # per protein (as in step 28)
for name, flag, sk in [("L0 theoretical-mass flag (submitted)", hiT, "T"), ("L1 gel-mass flag (apparent atlas)", hiA, "A"), ("L1b gel-mass flag (ladder-calibrated scale)", hiL, "L")]:
    fd = dict(flag); lw, lu = lit_rate(flag, False)
    rows.append(dict(layer=name, documented_sensitivity=doc_rate(cg.map(fd).fillna(False).to_numpy(bool)), reference_flag_rate=SH[sk],   # the mass-only flag does not depend on the line, so the reference is the proteome share (as in step 18)

                     literature_flag_rate=lw, unweighted_all_combinations_flag_rate=lu, proteome_share_high=SH[sk]))
lw, lu = lit_rate(None, True)
rows.append(dict(layer="L2 sample check alone (RNA < 1 nTPM in the line)", documented_sensitivity=doc_rate(lowexp_doc), reference_flag_rate=ref_rate_expr_only(),
                 literature_flag_rate=lw, unweighted_all_combinations_flag_rate=lu, proteome_share_high=np.nan))
for name, flag in [("L3 gel-mass flag AND sample check", hiA), ("L3b ladder-scale flag AND sample check", hiL), ("L3t theoretical flag AND sample check", hiT)]:
    fd = dict(flag); lw, lu = lit_rate(flag, True)
    rows.append(dict(layer=name, documented_sensitivity=doc_rate(cg.map(fd).fillna(False).to_numpy(bool) & lowexp_doc), reference_flag_rate=ref_rate(fd, True),
                     literature_flag_rate=lw, unweighted_all_combinations_flag_rate=lu, proteome_share_high=np.nan))
cv = pd.read_csv(RES / "19_claim_plausibility/cv_performance.tsv", sep="\t")
r = cv[(cv.cv == "leave_one_protein_out") & (cv.features == "expression_only") & (cv.model == "logistic")].iloc[0]
rows.append(dict(layer="L4 claim model, top 10% flagged (held-out proteins)", documented_sensitivity=float(r.claim_weighted_sensitivity_at_10pct_flag_rate), reference_flag_rate=0.10,
                 literature_flag_rate=np.nan, unweighted_all_combinations_flag_rate=np.nan, proteome_share_high=np.nan))
nn_dir = RES / "36_neural_expected_expression"
if (nn_dir / "uncertainty_and_workload.json").exists():
    nn_summary = json.loads((nn_dir / "uncertainty_and_workload.json").read_text()); nn_claims = pd.read_csv(nn_dir / "claim_table_with_neural_expected_expression.tsv", sep="\t")
    thr = nn_summary["workload"]["threshold_residual_log2"]; y_nn = nn_claims.y.to_numpy(); fl = nn_claims.nn_residual.to_numpy() < thr; w_nn = np.where(nn_claims.n_claims > 0, nn_claims.n_claims, 1)
    rows.append(dict(layer="L4n neural expected-expression check (label-free)", documented_sensitivity=float(np.average(fl[y_nn == 1], weights=w_nn[y_nn == 1])), reference_flag_rate=float(fl[y_nn == 0].mean()),
                     literature_flag_rate=nn_summary["workload"]["pct_pairs_flagged_publication_weighted"] / 100, unweighted_all_combinations_flag_rate=nn_summary["workload"]["pct_all_modelled_pairs_flagged"] / 100, proteome_share_high=np.nan))
C = pd.DataFrame(rows); C["LR_plus_vs_reference"] = C.documented_sensitivity / C.reference_flag_rate
C.to_csv(out / "narrowing_cascade.tsv", sep="\t", index=False)
S = {r_.layer: dict(sens=r_.documented_sensitivity, ref=r_.reference_flag_rate, lit=r_.literature_flag_rate, LR=r_.LR_plus_vs_reference) for r_ in C.itertuples()}
(out / "narrowing_cascade.json").write_text(json.dumps(S, indent=1, default=float))
pd.set_option("display.width", 250); print(C.round(3).to_string())
