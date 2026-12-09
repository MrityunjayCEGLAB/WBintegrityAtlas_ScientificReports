"""Step 64: the band-position check of the claimed protein, and an overall evidence status that combines the layers.

Band position (protein-level mass check, as in the Explorer evidence profile): a band at mass q is consistent with the claimed protein when q lies within 10% of
its theoretical mass or of its reference gel mass (measured by PUMBA, otherwise predicted), or, for a predicted gel mass, inside 0.9 x lower to 1.1 x upper
bound of the 80% prediction interval.

(1) Documented relabelling pairs (step 62): the published band came from the source protein, so it is placed at the source's gel mass (sensitivity: the
    source's theoretical mass). Pairs whose band fails the claimed protein's band-position check are detected by this layer; the others are those in which
    the source and the claimed protein run at about the same mass, which is what the neighbourhood priority describes.
(2) Genuine bands: ENCODE single observed bands from characterisations reviewed as compliant (step 52); how often a genuine band fails the check.
(3) Overall evidence status, a decision table rather than a score:
      inconsistent  - the band lies outside the claimed protein's expected position, or the sample check flags the claim (Eq. 24);
      unverified    - otherwise, no antibody supported for western blotting (T0-T2) or no protein-level evidence (UniProt PE2-PE4);
      consistent    - otherwise.
    Applied to the relabelling pairs, the claims in cell lines that cannot express the protein (band at the protein's own position), the 400 literature-
    weighted unselected claims of step 32 (band at the protein's own position) and the proteome.
Outputs: results/64_band_position/ (relabelling_band_position.tsv, encode_genuine_bands.tsv, overall_status.tsv, summary.json)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R

OUT = R / "64_band_position"; OUT.mkdir(parents=True, exist_ok=True)
ap = pd.read_csv(R / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t")
ap = ap[ap.gene_primary.notna()].drop_duplicates("gene_primary").set_index("gene_primary")
lay = pd.read_csv(R / "61_evidence_layers/protein_layers.tsv.gz", sep="\t")
lay = lay[lay.gene_primary.notna()].drop_duplicates("gene_primary").set_index("gene_primary")

def consistent(g, q):
    """Explorer rule: within 10% of the theoretical or the reference gel mass, or inside the widened 80% prediction interval of a predicted mass"""
    if g not in ap.index or not (q > 0): return np.nan
    r = ap.loc[g]; th = r.mw_kda; obs = r.observed_pumba_kda if r.observed_pumba_kda > 0 else np.nan
    ref = obs if obs == obs else r.apparent_kda
    near = lambda x: x == x and x > 0 and abs(q / x - 1) <= 0.10
    ok = near(th) or near(ref)
    if obs != obs and r.pred_lo80_kda == r.pred_lo80_kda:
        ok = ok or (0.9 * r.pred_lo80_kda <= q <= 1.1 * r.pred_hi80_kda)
    return bool(ok)

# (1) relabelling pairs
A = pd.read_csv(R / "62_detection_by_source/relabelling_pairs.tsv", sep="\t")
A["source_gel_kda"] = [ap.loc[g, "apparent_kda"] if g in ap.index else np.nan for g in A.source]
A["source_theoretical_kda"] = [ap.loc[g, "mw_kda"] if g in ap.index else np.nan for g in A.source]
A["band_consistent_gel"] = [consistent(c, q) for c, q in zip(A.claimed, A.source_gel_kda)]
A["band_consistent_theoretical"] = [consistent(c, q) for c, q in zip(A.claimed, A.source_theoretical_kda)]
A["claimed_tier"] = [lay.loc[g, "tier"] if g in lay.index else "" for g in A.claimed]
A["claimed_pe"] = [lay.loc[g, "pe"] if g in lay.index else np.nan for g in A.claimed]
A["claimed_priority_gel"] = [lay.loc[g, "class_apparent_atlas"] if g in lay.index else "" for g in A.claimed]
assert A.band_consistent_gel.notna().all()
def status(band_ok, sample_flag, tier, pe):
    if band_ok is False or sample_flag: return "inconsistent"
    if tier in ("T0", "T1", "T2") or (pe == pe and 2 <= pe <= 4): return "unverified"
    return "consistent"
A["overall_status"] = [status(b, False, t, p) for b, t, p in zip(A.band_consistent_gel, A.claimed_tier, A.claimed_pe)]
A.to_csv(OUT / "relabelling_band_position.tsv", sep="\t", index=False)
nA = len(A); inc = int((~A.band_consistent_gel.astype(bool)).sum())
same = A[A.band_consistent_gel.astype(bool)]

# (2) genuine bands (ENCODE, compliant characterisations, single observed band)
E = pd.read_csv(R / "52_antibody_validation_datasets/encode_band_sizes_parsed.tsv", sep="\t")
E = E[(E.kind == "observed") & (E.status4 == "compliant")]
single = E.groupby("characterization").band_kda.transform("size") == 1
E = E[single & E.gene_primary.notna()].copy()
E["band_consistent"] = [consistent(g, q) for g, q in zip(E.gene_primary, E.band_kda)]
E = E[E.band_consistent.notna()]
E.to_csv(OUT / "encode_genuine_bands.tsv", sep="\t", index=False)
false_flag = float((~E.band_consistent.astype(bool)).mean()); nE = int(len(E))
E["consistent_theoretical_only"] = [abs(q / m - 1) <= 0.10 for q, m in zip(E.band_kda, E.mw_kda)]
false_flag_theo = float((~E.consistent_theoretical_only).mean())

# genuine bands of unmeasured proteins: cross-validated gel-mass predictions for the 7,648 PUMBA proteins (step 35, averaged model), checked with the
# Explorer's rule
CV = pd.read_csv(R / "35_neural_migration_model/predictions_cv.tsv.gz", sep="\t")
_res = CV.l2r - CV.pred_l2r_cv_f; _lo, _hi = np.percentile(_res, [10, 90])
_pr = CV.mw_kda * 2 ** CV.pred_l2r_cv_f; _q = CV.obs
_ok = (abs(_q / CV.mw_kda - 1) <= 0.10) | (abs(_q / _pr - 1) <= 0.10) | ((_q >= 0.9 * CV.mw_kda * 2 ** (CV.pred_l2r_cv_f + _lo)) & (_q <= 1.1 * CV.mw_kda * 2 ** (CV.pred_l2r_cv_f + _hi)))
cv_false_flag = float(1 - _ok.mean()); cv_false_flag_theo = float(1 - (abs(_q / CV.mw_kda - 1) <= 0.10).mean())

# (3) overall status of the other case sets
B = pd.read_csv(R / "62_detection_by_source/cell_line_claims.tsv", sep="\t")
B["pe"] = [lay.loc[g, "pe"] if g in lay.index else np.nan for g in B.gene]
B["overall_status"] = [status(True, bool(f), t, p) for f, t, p in zip(B.decision_rule_eq24, B.tier, B.pe)]
sc = pd.read_csv(R / "32_claim_scenarios/scenarios.tsv", sep="\t"); D = sc[sc.family.str.startswith("D ")].copy()
D["tier"] = [lay.loc[g, "tier"] if g in lay.index else "" for g in D.gene]; D["pe"] = [lay.loc[g, "pe"] if g in lay.index else np.nan for g in D.gene]
D["overall_status"] = [status(True, bool(t) or bool(n), ti, p) for t, n, ti, p in zip(D.flag_trained, D.flag_neural, D.tier, D.pe)]
P = lay.reset_index()
P["overall_status"] = [status(True, False, t, p) for t, p in zip(P.tier, P.pe)]
def dist(x, w=None):
    v = x.value_counts(normalize=True) if w is None else x.groupby(x).apply(lambda s: w.loc[s.index].sum()) / w.sum()
    return {k: round(100 * float(v.get(k, 0)), 1) for k in ("inconsistent", "unverified", "consistent")}
rows = [dict(set="Documented relabelling pairs (band at the source's gel mass)", n=nA, **dist(A.overall_status)),
        dict(set="Claims in cell lines that cannot express the protein (claim-weighted)", n=int(B.n_claims.sum()), **dist(B.overall_status, B.n_claims)),
        dict(set="Literature-weighted unselected claims (band at the protein's own position)", n=int(len(D)), **dist(D.overall_status)),
        dict(set="All human proteins (band at the protein's own position, no sample check)", n=int(len(P)), **dist(P.overall_status))]
OS = pd.DataFrame(rows); OS.to_csv(OUT / "overall_status.tsv", sep="\t", index=False)
S = dict(n_pairs=nA, pairs_band_inconsistent_gel=inc, pairs_band_inconsistent_theoretical=int((~A.band_consistent_theoretical.astype(bool)).sum()),
         pairs_band_consistent=int(len(same)), pairs_band_consistent_in_high_priority=int((same.claimed_priority_gel == "high").sum()),
         pairs_band_consistent_list=[f"{c}->{s}" for c, s in zip(same.claimed, same.source)],
         cv_genuine_band_false_flag_pct=round(100 * cv_false_flag, 1), cv_genuine_band_false_flag_theoretical_only_pct=round(100 * cv_false_flag_theo, 1), cv_n=int(len(CV)),
         lr_band_position=round((inc / nA) / cv_false_flag, 1),
         literature_claims_unmeasured_pct=round(100 * float(np.mean([ap.loc[g, "apparent_source"] != "measured (PUMBA)" if g in ap.index else True for g in D.gene])), 1),
         encode_genuine_single_bands=nE, encode_false_flag_pct=round(100 * false_flag, 1), encode_false_flag_theoretical_only_pct=round(100 * false_flag_theo, 1),
         overall_status=rows)
json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)
pd.set_option("display.width", 220); print(json.dumps({k: v for k, v in S.items() if k != "overall_status"}, indent=1, default=float)); print(OS.to_string(index=False))
