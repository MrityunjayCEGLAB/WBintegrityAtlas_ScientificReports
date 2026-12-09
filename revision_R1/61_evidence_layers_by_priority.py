"""Step 61: how the evidence layers relate to the molecular-weight priority classes.

1. Antibody-evidence tier (T0-T4, step 47) against the priority class of the protein's neighbourhood (theoretical-mass atlas and
   gel-mass atlas, step 28): counts, row percentages, chi-square test of independence and Cramer's V; Spearman correlation of the
   tier with the neighbourhood score.
2. Leading term of the audit-burden score (Eq. 1) of every neighbourhood: density 0.05*min(N,400), markers 5*M, signalling 1.5*S,
   families 0.75*F; the term contributing most points is the 'leading term'. Summarised for neighbourhoods and for proteins.
3. Protein-level layers: high-priority neighbourhood (gel-mass atlas), no antibody supported for western blotting (tiers T0-T2),
   no protein-level evidence (UniProt PE2-PE4); counts, overlaps and their association (Fisher's exact test).
4. Claim level: which check of the decision rule (Eq. 24) flagged the documented and the literature-weighted claims (step 32).

Outputs: results/61_evidence_layers/ (tier_by_priority.tsv, bin_leading_terms.tsv, protein_layers.tsv.gz, summary.json).
"""
import json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

import sys; sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R, GH
OUT = R / "61_evidence_layers"; OUT.mkdir(parents=True, exist_ok=True)
CLS = ["routine", "elevated", "high"]; TIERS = ["T0", "T1", "T2", "T3", "T4"]

tiers = pd.read_csv(R / "47_antibody_tiers/protein_antibody_tiers.tsv", sep="\t")
app = pd.read_csv(R / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")
pe = pd.read_csv(R / "44_missing_proteins/protein_existence.tsv", sep="\t")[["accession", "pe", "missing"]]
df = tiers.merge(app[["accession", "class_theoretical_atlas", "class_apparent_atlas", "apparent_kda"]], on="accession", how="left").merge(pe, on="accession", how="left")
assert len(df) == len(tiers) == 20652, len(df)
assert (df.audit_priority == df.class_theoretical_atlas).all()

# bins: score terms and leading term
th = pd.read_csv(GH / "reference_full_output/mw_bin_summary.csv")
th = th.rename(columns={"bin_start_kda": "start", "bin_end_kda": "end", "protein_count": "N", "marker_count": "M", "signaling_prefix_count": "S",
                        "family_count": "F", "audit_burden_score": "score", "audit_priority": "cls"})
ap = pd.read_csv(R / "28_apparent_mass_atlas/bin_table_apparent.tsv", sep="\t")
TERMS = ["density", "markers", "signalling", "families"]
def terms(b):
    b = b.copy()
    b["density"] = 0.05 * b.N.clip(upper=400); b["markers"] = 5.0 * b.M; b["signalling"] = 1.5 * b.S; b["families"] = 0.75 * b.F
    assert np.allclose(b[TERMS].sum(axis=1), b.score, atol=0.011), "score decomposition"
    b["leading_term"] = b[TERMS].idxmax(axis=1)
    b["leading_share"] = b[TERMS].max(axis=1) / b.score.where(b.score > 0)
    return b[["start", "end", "N", "M", "S", "F", "score", "cls"] + TERMS + ["leading_term", "leading_share"]]
bins = {"theoretical": terms(th), "gel": terms(ap)}
pd.concat([v.assign(atlas=k) for k, v in bins.items()]).to_csv(OUT / "bin_leading_terms.tsv", sep="\t", index=False)

def bin_of(b, mw):
    i = np.searchsorted(b.start.values, mw, side="right") - 1
    return np.clip(i, 0, len(b) - 1)
df["lead_theoretical"] = bins["theoretical"].leading_term.values[bin_of(bins["theoretical"], df.mw_kda.values)]
df["lead_gel"] = bins["gel"].leading_term.values[bin_of(bins["gel"], df.apparent_kda.values)]

S = {}
for atlas, b in bins.items():
    hb = b[b.cls == "high"]
    cls_col = "class_theoretical_atlas" if atlas == "theoretical" else "class_apparent_atlas"
    lead_col = "lead_theoretical" if atlas == "theoretical" else "lead_gel"
    hp = df[df[cls_col] == "high"]
    S[f"leading_term_{atlas}"] = {
        "high_bins_by_leading_term": hb.leading_term.value_counts().reindex(TERMS, fill_value=0).astype(int).to_dict(),
        "all_bins_by_leading_term": b.leading_term.value_counts().reindex(TERMS, fill_value=0).astype(int).to_dict(),
        "high_priority_proteins_by_leading_term_pct": (100 * hp[lead_col].value_counts(normalize=True)).reindex(TERMS, fill_value=0).round(1).to_dict(),
        "mean_points_in_high_bins": hb[TERMS].mean().round(2).to_dict(),
        "mean_share_of_score_in_high_bins_pct": (100 * hb[TERMS].sum() / hb.score.sum()).round(1).to_dict(),
        "n_high_bins": int(len(hb)), "n_high_bins_at_density_cap": int((hb.N >= 400).sum()),
    }

# tier x priority class
rows = []
for atlas, col in (("theoretical", "class_theoretical_atlas"), ("gel", "class_apparent_atlas")):
    ct = pd.crosstab(df[col], df.tier).reindex(index=CLS, columns=TIERS, fill_value=0)
    chi2, p, dof, _ = stats.chi2_contingency(ct.values)
    V = float(np.sqrt(chi2 / (ct.values.sum() * (min(ct.shape) - 1))))
    sc = bins[atlas].score.values[bin_of(bins[atlas], (df.mw_kda if atlas == "theoretical" else df.apparent_kda).values)]
    rho, prho = stats.spearmanr(df.tier.str[1].astype(int), sc)
    for c in CLS:
        r = ct.loc[c]
        rows.append(dict(atlas=atlas, priority=c, n=int(r.sum()), **{t: int(r[t]) for t in TIERS}, **{t + "_pct": round(100 * r[t] / r.sum(), 1) for t in TIERS},
                         T3_T4_pct=round(100 * (r.T3 + r.T4) / r.sum(), 1), T0_T2_pct=round(100 * (r.T0 + r.T1 + r.T2) / r.sum(), 1)))
    pct_high_by_tier = {t: round(100 * ct.loc["high", t] / ct[t].sum(), 1) for t in TIERS}
    S[f"tier_by_priority_{atlas}"] = dict(chi2=round(float(chi2), 1), dof=int(dof), p=float(p), cramers_v=round(V, 3),
                                          spearman_tier_vs_bin_score=round(float(rho), 3), spearman_p=float(prho),
                                          pct_in_high_by_tier=pct_high_by_tier, pct_all_in_high=round(100 * (df[col] == "high").mean(), 1))
tp = pd.DataFrame(rows); tp.to_csv(OUT / "tier_by_priority.tsv", sep="\t", index=False)

# protein-level layers (gel-mass atlas, as in the Explorer)
df["L_mass_high"] = df.class_apparent_atlas == "high"
df["L_antibody_weak"] = df.tier.isin(["T0", "T1", "T2"])
df["L_missing"] = df.pe.between(2, 4)
n = len(df)
def pct(x): return round(100 * x / n, 1)
both = df.L_mass_high & df.L_antibody_weak
odds, pf = stats.fisher_exact(pd.crosstab(df.L_mass_high, df.L_antibody_weak).values)
S["protein_layers_gel_atlas"] = dict(
    n=n, pct_high=pct(df.L_mass_high.sum()), pct_antibody_weak=pct(df.L_antibody_weak.sum()), pct_missing=pct(df.L_missing.sum()),
    pct_high_and_antibody_weak=pct(both.sum()), pct_high_and_missing=pct((df.L_mass_high & df.L_missing).sum()),
    pct_high_with_T3_T4=round(100 * (df.L_mass_high & ~df.L_antibody_weak).sum() / df.L_mass_high.sum(), 1),
    pct_antibody_weak_among_high=round(100 * both.sum() / df.L_mass_high.sum(), 1),
    pct_antibody_weak_among_not_high=round(100 * (~df.L_mass_high & df.L_antibody_weak).sum() / (~df.L_mass_high).sum(), 1),
    fisher_odds_ratio_high_vs_weak=round(float(odds), 3), fisher_p=float(pf))
df[["accession", "gene_primary", "mw_kda", "apparent_kda", "class_theoretical_atlas", "class_apparent_atlas", "lead_theoretical", "lead_gel", "tier", "pe",
    "L_mass_high", "L_antibody_weak", "L_missing"]].to_csv(OUT / "protein_layers.tsv.gz", sep="\t", index=False)

# claim level: which check of Eq. 24 flagged the claim (step 32 scenarios)
sc = pd.read_csv(R / "32_claim_scenarios/scenarios.tsv", sep="\t")
def which(sub, weight=None):
    t, nn = sub.flag_trained.astype(bool), sub.flag_neural.astype(bool)
    k = dict(trained_only=int((t & ~nn).sum()), neural_only=int((~t & nn).sum()), both=int((t & nn).sum()), neither=int((~t & ~nn).sum()), n=int(len(sub)))
    if weight is not None:
        w = sub[weight]; k["claim_weighted_pct_flagged"] = round(100 * w[t | nn].sum() / w.sum(), 1)
    return k
S["claims_which_check"] = {"documented_combinations": which(sc[sc.family.str.startswith("A ")], "weight"),
                           "literature_weighted_random_claims": which(sc[sc.family.str.startswith("D ")])}
casc = pd.read_csv(R / "29_narrowing_cascade/narrowing_cascade.tsv", sep="\t")
S["narrowing_cascade"] = casc.set_index("layer")[["documented_sensitivity", "literature_flag_rate", "proteome_share_high", "LR_plus_vs_reference"]].round(3).to_dict(orient="index")
json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)
print(tp.to_string(index=False)); print(json.dumps(S, indent=1, default=float))
