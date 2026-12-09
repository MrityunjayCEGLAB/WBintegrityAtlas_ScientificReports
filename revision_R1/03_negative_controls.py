"""Step 3: negative controls and background comparisons for the documented substitution cases.

Question: is it surprising that the proteins in the documented substitution cases fall in high-audit-priority 2-kDa bins?
Null models (20,000 random gene sets of the same size as the case set):
  N1 all proteins in the proteome
  N2 proteins within the usual western-blot working range (20-80 kDa)
  N3 'well-characterised' proteins only (UniProt annotation score 5), to mimic the fact that case proteins are famous
  N4 proteins carrying no marker / signalling / family tag (priority then depends on MW only)
  N5 MW-matched: each case protein is replaced by a random protein within +/-5 kDa of its mass
Also: AUC of case proteins vs background for the bin score / ECN / contextual burden, and the positive likelihood ratio implied by the base rate.
Outputs: results/03_negative_controls/
"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from scipy.stats import mannwhitneyu
out = RES / "03_negative_controls"; out.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261127)
df = load_atlas("human"); df["gene_upper"] = df.gene_primary.fillna("").str.upper()
df["is_high"] = df.audit_priority.eq("high")
df["ecn_pct"] = df.mw_effective_candidate_number.rank(pct=True)
df["bin_score_pct"] = df.audit_burden_score.rank(pct=True)
df["burden_pct"] = df.contextual_audit_burden_index.rank(pct=True)

PAPER_SET = ["ACTB", "MAPK14", "MAPK11", "MAPK13", "MAP2K3", "MAPK3", "JUN", "JUNB", "JUND", "CCNA2", "FOSL1", "HSPB1", "GAPDH"]   # genes named in Results / Fig. 3D legend
CODE_SET = ["ACTB", "MAPK13", "MAPK14", "MAP2K3", "MAPK3", "JUN", "FOSL1", "CCNA2", "HSPB1", "GAPDH"]                            # CASE_PROTEINS (human) in the released code
feat = REV / "inputs/human_uniprot_features.tsv"
if feat.exists():
    uf = pd.read_csv(feat, sep="\t", low_memory=False); df = df.merge(uf[["Entry", "Annotation"]].rename(columns={"Entry": "accession", "Annotation": "annotation_score"}), on="accession", how="left")
else:
    df["annotation_score"] = np.nan

def case_table(genes):
    """One row per case gene with its MW, bin, priority and percentiles."""
    rows = []
    for g in genes:
        h = df[df.gene_upper == g]
        if len(h) != 1: print("WARNING gene", g, "matches", len(h))
        r = h.iloc[0]
        rows.append(dict(gene=g, accession=r.accession, mw_kda=round(r.mw_kda, 2), bin=r.mw_bin_label, priority=r.audit_priority, bin_score=r.audit_burden_score, bin_score_percentile=round(r.bin_score_pct, 3),
                         ECN=round(r.mw_effective_candidate_number, 1), ECN_percentile=round(r.ecn_pct, 3), contextual_burden_percentile=round(r.burden_pct, 3), annotation_score=r.annotation_score,
                         is_marker=r.is_marker, is_signalling=r.is_signaling_prefix, families=r.families))
    return pd.DataFrame(rows)

res_rows = []
for name, genes in [("paper_13_genes", PAPER_SET), ("code_10_genes", CODE_SET)]:
    ct = case_table(genes); ct.to_csv(out / f"case_proteins_{name}.tsv", sep="\t", index=False)
    idx = df.index[df.gene_upper.isin(genes)].to_numpy(); n = len(idx); k_obs = int(df.loc[idx, "is_high"].sum()); ecn_obs = df.loc[idx, "ecn_pct"].mean(); bs_obs = df.loc[idx, "bin_score_pct"].mean(); bp_obs = df.loc[idx, "burden_pct"].mean()
    pools = {"N1_all_proteins": np.arange(len(df)), "N2_20_80kDa": np.where((df.mw_kda >= 20) & (df.mw_kda <= 80))[0],
             "N4_no_annotation_tags": np.where(~(df.is_marker.astype(str).str.lower().eq("true") | df.is_signaling_prefix.astype(str).str.lower().eq("true") | df.families.fillna("").ne("")))[0]}
    if df.annotation_score.notna().any(): pools["N3_annotation_score_5"] = np.where((df.annotation_score == 5) & df.gene_primary.notna())[0]
    ND = 20000
    for pname, pool in pools.items():
        k, e, b, p_ = [], [], [], []
        for _ in range(ND):
            s = rng.choice(pool, n, replace=False); k.append(df.is_high.to_numpy()[s].sum()); e.append(df.ecn_pct.to_numpy()[s].mean()); b.append(df.bin_score_pct.to_numpy()[s].mean()); p_.append(df.burden_pct.to_numpy()[s].mean())
        k, e, b, p_ = map(np.array, (k, e, b, p_))
        res_rows.append(dict(case_set=name, null=pname, pool_size=len(pool), pool_pct_in_high_bins=100 * df.is_high.to_numpy()[pool].mean(), n_case=n, observed_in_high=k_obs, expected_in_high=float(k.mean()),
                             P_null_ge_observed=float((np.sum(k >= k_obs) + 1) / (ND + 1)), obs_mean_ECN_pct=ecn_obs, null_mean_ECN_pct=float(e.mean()), P_ECN=float((np.sum(e >= ecn_obs) + 1) / (ND + 1)),
                             obs_mean_binscore_pct=bs_obs, null_mean_binscore_pct=float(b.mean()), P_binscore=float((np.sum(b >= bs_obs) + 1) / (ND + 1)),
                             obs_mean_burden_pct=bp_obs, null_mean_burden_pct=float(p_.mean()), P_burden=float((np.sum(p_ >= bp_obs) + 1) / (ND + 1))))
    # MW-matched null: each case protein replaced by a random protein within +/-5 kDa
    pools_m = [np.where(np.abs(df.mw_kda.to_numpy() - df.mw_kda.to_numpy()[i]) <= 5)[0] for i in idx]
    ih, ep, bp_, pp = df.is_high.to_numpy(), df.ecn_pct.to_numpy(), df.bin_score_pct.to_numpy(), df.burden_pct.to_numpy()
    k, e, b, p_ = [], [], [], []
    for _ in range(ND):
        js = np.array([rng.choice(pl) for pl in pools_m]); k.append(ih[js].sum()); e.append(ep[js].mean()); b.append(bp_[js].mean()); p_.append(pp[js].mean())
    k, e, b, p_ = map(np.array, (k, e, b, p_))
    res_rows.append(dict(case_set=name, null="N5_MW_matched_within_5kDa", pool_size=np.nan, pool_pct_in_high_bins=np.nan, n_case=n, observed_in_high=k_obs, expected_in_high=float(k.mean()), P_null_ge_observed=float((np.sum(k >= k_obs) + 1) / (ND + 1)),
                         obs_mean_ECN_pct=ecn_obs, null_mean_ECN_pct=float(e.mean()), P_ECN=float((np.sum(e >= ecn_obs) + 1) / (ND + 1)), obs_mean_binscore_pct=bs_obs, null_mean_binscore_pct=float(b.mean()), P_binscore=float((np.sum(b >= bs_obs) + 1) / (ND + 1)),
                         obs_mean_burden_pct=bp_obs, null_mean_burden_pct=float(p_.mean()), P_burden=float((np.sum(p_ >= bp_obs) + 1) / (ND + 1))))
    # AUC (Mann-Whitney) of case vs. all other proteins and vs. other 20-80 kDa proteins
    for nm, col in [("bin_score", "audit_burden_score"), ("ECN", "mw_effective_candidate_number"), ("contextual_burden", "contextual_audit_burden_index")]:
        for bg_name, bg in [("all_other_proteins", ~df.index.isin(idx)), ("other_20_80kDa_proteins", (~df.index.isin(idx)) & (df.mw_kda >= 20) & (df.mw_kda <= 80))]:
            x, y = df.loc[idx, col].to_numpy(float), df.loc[bg, col].to_numpy(float); u = mannwhitneyu(x, y, alternative="greater")
            res_rows.append(dict(case_set=name, null=f"AUC_{nm}_vs_{bg_name}", AUC=u.statistic / (len(x) * len(y)), P_mannwhitney=u.pvalue, n_case=n))
    # base-rate implied likelihood ratio
    base = df.is_high.mean(); sens = k_obs / n
    res_rows.append(dict(case_set=name, null="LR_positive_of_high_priority_flag", observed_in_high=k_obs, n_case=n, base_rate_high=base, sensitivity=sens, specificity=1 - base, LR_plus=sens / base if base > 0 else np.nan, max_possible_LR_plus=1 / base))
R = pd.DataFrame(res_rows); R.to_csv(out / "negative_control_results.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(R.round(4).to_string())
