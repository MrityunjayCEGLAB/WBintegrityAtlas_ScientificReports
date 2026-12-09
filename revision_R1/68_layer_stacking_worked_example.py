"""Step 68: how the evidence layers combine on the same benchmarks, and a worked example from two documented misconduct findings.

(1) Layer table. For the three benchmark sets of step 64 (documented relabelling pairs (38 ordered pairs, 17 documents; band placed at the gel mass of the
    source protein), claims in cell lines that cannot express the protein (230 claims, 25 protein-cell line combinations, 10 proteins; claim-weighted) and
    400 literature-weighted unselected claims, step 32), the share flagged by each layer alone and by the combined decision table (Eq. 24):
      theoretical-mass neighbourhood of high priority; gel-mass neighbourhood of high priority; band outside the expected position of the claimed protein;
      expression check of the claimed sample (Eq. 24); antibody or existence evidence absent (tiers T0-T2 or UniProt PE2-PE4); contradicted (band or
      expression); contradicted or in a high-priority gel-mass neighbourhood.
    95% intervals are cluster bootstrap intervals (2,000 resamples) that resample whole documents (relabelling pairs) or whole proteins (the two claim
    sets), so that pairs from one investigation or claims about one protein are not treated as independent.
(2) Worked example. Two relabellings established in US Office of Research Integrity findings [29; ORI case summaries Eckert RL and Zhang L] are run through the command-line
    tool, which applies the data and rules of the Explorer: MEKK1 (MAP3K1) bands reused from a MEK6 (MAP2K6) image (keratinocytes; HaCaT, the
    keratinocyte line of the Human Protein Atlas panel), and myogenin (MYOG) bands reused from a GAPDH image (myoblasts; Rh30, a myogenic line). The band
    is placed at the gel mass of the documented source.
Figure 7 of the manuscript is drawn from these outputs by 68b_figure_8.py.
Outputs: results/68_layer_stacking/ (layer_table.tsv, worked_example_*.txt, worked_example_candidates.tsv, summary.json)."""
import json, re, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R

OUT = R / "68_layer_stacking"; OUT.mkdir(parents=True, exist_ok=True)
from common import GH   # repository folder (set in common.py)
rng = np.random.default_rng(68)
lay = pd.read_csv(R / "61_evidence_layers/protein_layers.tsv.gz", sep="\t"); lay = lay[lay.gene_primary.notna()].drop_duplicates("gene_primary").set_index("gene_primary")
weak = lambda g: (lay.loc[g, "tier"] in ("T0", "T1", "T2")) or (2 <= lay.loc[g, "pe"] <= 4) if g in lay.index else True
hi_th = lambda g: g in lay.index and lay.loc[g, "class_theoretical_atlas"] == "high"
hi_gel = lambda g: g in lay.index and lay.loc[g, "class_apparent_atlas"] == "high"

A = pd.read_csv(R / "64_band_position/relabelling_band_position.tsv", sep="\t")
A = A.assign(cluster=A.document_id, w=1.0, L_th=[hi_th(g) for g in A.claimed], L_gel=[hi_gel(g) for g in A.claimed], L_band=~A.band_consistent_gel.astype(bool),
             L_sample=np.nan, L_weak=[weak(g) for g in A.claimed])
B = pd.read_csv(R / "62_detection_by_source/cell_line_claims.tsv", sep="\t")
B = B.assign(cluster=B.gene, w=B.n_claims.astype(float), L_th=[hi_th(g) for g in B.gene], L_gel=[hi_gel(g) for g in B.gene], L_band=False,
             L_sample=B.decision_rule_eq24.astype(bool), L_weak=[weak(g) for g in B.gene])
D = pd.read_csv(R / "32_claim_scenarios/scenarios.tsv", sep="\t"); D = D[D.family.str.startswith("D ")].copy()
D = D.assign(cluster=D.gene, w=1.0, L_th=[hi_th(g) for g in D.gene], L_gel=[hi_gel(g) for g in D.gene], L_band=False,
             L_sample=(D.flag_trained.astype(bool) | D.flag_neural.astype(bool)), L_weak=[weak(g) for g in D.gene])
for X in (A, B, D):
    s = X.L_sample.fillna(False).astype(bool)
    X["L_contra"] = X.L_band.astype(bool) | s
    X["L_contra_or_hi"] = X.L_contra | X.L_gel.astype(bool)
    X["L_unverified"] = ~X.L_contra & X.L_weak.astype(bool)
SETS = [("relabel", "Documented relabelling pairs", A), ("impossible", "Claims in cell lines that cannot express the protein", B),
        ("unselected", "Literature-weighted unselected claims", D)]
LAYERS = [("L_th", "Theoretical-mass neighbourhood of high priority"), ("L_gel", "Gel-mass neighbourhood of high priority"),
          ("L_band", "Band outside the expected position"), ("L_sample", "Expression check of the sample (Eq. 24)"),
          ("L_weak", "No supported antibody or protein-level evidence"), ("L_contra", "Contradicted (band position or expression)"),
          ("L_contra_or_hi", "Contradicted or in a high-priority gel-mass neighbourhood")]


def share(X, col):
    v = X[col]
    if v.isna().all(): return np.nan
    return float((v.astype(bool) * X.w).sum() / X.w.sum())


def cboot(X, col, Rn=2000):
    if X[col].isna().all(): return (np.nan, np.nan)
    g = X.assign(_f=X[col].astype(bool) * X.w).groupby("cluster")[["_f", "w"]].sum()          # per-cluster flagged weight and total weight
    f, w = g._f.to_numpy(float), g.w.to_numpy(float); k = len(g)
    idx = rng.integers(0, k, (Rn, k)); out = f[idx].sum(1) / w[idx].sum(1)
    return float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))


rows = []
for key, name, X in SETS:
    for col, lab in LAYERS:
        p = share(X, col); lo, hi = cboot(X, col)
        rows.append(dict(benchmark=name, key=key, n=int(len(X)) if key != "impossible" else int(X.n_claims.sum()), n_clusters=int(X.cluster.nunique()),
                         layer=lab, col=col, pct=None if p != p else round(100 * p, 1), ci_lo=None if lo != lo else round(100 * lo, 1), ci_hi=None if hi != hi else round(100 * hi, 1)))
LT = pd.DataFrame(rows); LT.to_csv(OUT / "layer_table.tsv", sep="\t", index=False)
# ratio of documented to unselected flags, gel-mass neighbourhood versus decision table (claims in cell lines that cannot express the protein)
gp = lambda k, c: float(LT[(LT.key == k) & (LT.col == c)].pct.iloc[0])
S = dict(layer_table=rows, ratio_neighbourhood=round(gp("impossible", "L_th") / gp("unselected", "L_th"), 2), ratio_contradicted=round(gp("impossible", "L_contra") / gp("unselected", "L_contra"), 2))

# worked example (command-line tool, same data and rules as the Explorer)
def run(gene, line, mw, tissue):
    p = subprocess.run([sys.executable, str(GH / "wb_check_claim.py"), gene, line, "--mw", str(mw), "--tissue", tissue], capture_output=True, text=True, cwd=str(GH))
    return p.stdout


ap = pd.read_csv(R / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t").drop_duplicates("gene_primary").set_index("gene_primary")
EX = [dict(key="mekk1", claimed="MAP3K1", label="MEKK1 (MAP3K1)", source="MAP2K6", source_label="MEK6", line="HaCaT", tissue="skin",
           finding="Office of Research Integrity, case summary Eckert RL"),
      dict(key="myogenin", claimed="MYOG", label="myogenin (MYOG)", source="GAPDH", source_label="GAPDH", line="Rh30", tissue="skeletal muscle",
           finding="Office of Research Integrity, case summary Zhang L")]
for e in EX:
    e["band"] = round(float(ap.loc[e["source"], "apparent_kda"]), 2)
    txt = run(e["claimed"], e["line"], e["band"], e["tissue"]); (OUT / f"worked_example_{e['key']}.txt").write_text(txt)
    e["candidates"] = [(m.group(1), float(m.group(2)), float(m.group(4))) for m in re.finditer(r"^\s{2}(\S+)\s+([\d.]+) kDa\s+delta\s+([+\-][\d.]+)\s+[\d.]+ nTPM\s+share\s+([\d.]+)%", txt, re.M)]
    e["status"] = re.search(r"Overall status:\s+(.+)", txt).group(1).strip()
    e["priority"] = re.search(r"neighbourhood priority \(gel-mass atlas\): (\w+)", txt).group(1)
    e["runs"] = re.search(r"Runs on SDS-PAGE:\s+(.+)", txt).group(1).strip()
    e["tier"] = re.search(r"Antibody tier:\s+(\S+)", txt).group(1)
    e["markers"] = re.search(r"common markers with antibodies in the window: (.+)", txt).group(1).strip() if "common markers with antibodies" in txt else ""
    r = ap.loc[e["claimed"]]; e["theoretical"] = float(r.mw_kda); e["gel"] = float(r.apparent_kda); e["source_gel"] = float(ap.loc[e["source"], "apparent_kda"])
    e["measured"] = bool(r.observed_pumba_kda > 0); e["lo80"] = float(r.pred_lo80_kda) if r.pred_lo80_kda == r.pred_lo80_kda else None
    e["hi80"] = float(r.pred_hi80_kda) if r.pred_hi80_kda == r.pred_hi80_kda else None
    e["source_rank"] = 1 + [c[0] for c in e["candidates"]].index(e["source"]) if e["source"] in [c[0] for c in e["candidates"]] else None
    print(e["claimed"], e["band"], e["status"], "source rank", e["source_rank"], flush=True)
S["worked_example"] = [{k: v for k, v in e.items()} for e in EX]
pd.DataFrame([dict(example=e["label"], finding=e["finding"], claimed=e["claimed"], documented_source=e["source"], cell_line=e["line"], band_kda=e["band"],
                   claimed_theoretical_kda=round(e["theoretical"], 2), claimed_gel_kda=round(e["gel"], 2), gel_mass="measured" if e["measured"] else "predicted",
                   pred_lo80_kda=e["lo80"], pred_hi80_kda=e["hi80"], neighbourhood_priority=e["priority"], antibody_tier=e["tier"], overall_status=e["status"],
                   candidate_rank=i + 1, candidate=c_[0], candidate_kda=c_[1], share_of_expected_signal_pct=c_[2])
              for e in EX for i, c_ in enumerate(e["candidates"])]).to_csv(OUT / "worked_example_candidates.tsv", sep="\t", index=False)
json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)

pd.set_option("display.width", 220); print(LT[["key", "layer", "pct", "ci_lo", "ci_hi", "n", "n_clusters"]].to_string(index=False)); print(S["ratio_neighbourhood"], S["ratio_contradicted"])
