"""Step 62: which documented cases each layer detects, kept separate by source.

Case sources (never merged; each model was trained or evaluated on one source only):
  A. documented relabelling pairs (US ORI case summaries and journal correction / retraction notices; 38 ordered claimed-to-source pairs, step 13/16);
  B. published claims of proteins in cell lines that cannot express them (S. David preprint; 25 protein-cell line combinations, 230 claims, steps 15/19/36);
  C. the 13 proteins of the documented substitution cases mapped in the submitted manuscript (step 03);
  D. cell-line problems (Cellosaurus misidentified / contaminated lines, step 46) - checked against source B.
For every case and every layer (mass neighbourhood, antibody evidence, sample expression, and for relabelling the source-side signals) the table states
whether the layer flags it. An antibody-only rule (claimed protein without an antibody supported for western blotting, tiers T0-T2) is evaluated on each
source and on 400 literature-weighted unselected claims (step 32), ignoring mass and expression.

Outputs: results/62_detection_by_source/ (relabelling_pairs.tsv, cell_line_claims.tsv, case_proteins_13.tsv, layer_summary.tsv, antibody_only_rules.tsv,
summary.json)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R

OUT = R / "62_detection_by_source"; OUT.mkdir(parents=True, exist_ok=True)
lay = pd.read_csv(R / "61_evidence_layers/protein_layers.tsv.gz", sep="\t")
ab = pd.read_csv(R / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")[["accession", "antibodies", "is_marker_b"]]
P = lay.merge(ab, on="accession", how="left")
P["antibodies"] = P.antibodies.fillna(0)
P = P[P.gene_primary.notna()].drop_duplicates("gene_primary").set_index("gene_primary")
P["ab_rank_pct"] = P.antibodies.rank(ascending=False, method="average") / len(P)       # 0 = most catalogued antibodies
weak = lambda g: P.loc[g, "tier"] in ("T0", "T1", "T2") if g in P.index else np.nan
nv = lambda g: P.loc[g, "tier"] != "T4" if g in P.index else np.nan

# A. documented relabelling pairs
rk = pd.read_csv(R / "16_source_ranking/per_pair_rank_leave_one_document_out.tsv", sep="\t")
F = rk[rk.model == "logistic_F_all_9_with_publications"][["case_id", "claimed", "source", "rank", "rank_pct"]]
pa = pd.read_csv(R / "13_pair_level/pairs_analysed.tsv", sep="\t")[["case_id", "document_id", "evidence_class", "mw_claimed", "mw_source", "abs_delta_kda", "source_is_marker"]]
pc = pd.read_csv(R / "41_antibody_availability/pairs_antibody_counts.tsv", sep="\t")[["claimed", "source", "src_ab", "within_10pct", "rank_by_antibodies", "candidates_within_10pct"]].drop_duplicates(["claimed", "source"])
A = F.merge(pa, on="case_id", how="left").merge(pc, on=["claimed", "source"], how="left")
assert len(A) == 38, len(A)
A["claimed_priority_gel"] = [P.loc[g, "class_apparent_atlas"] if g in P.index else "" for g in A.claimed]
A["claimed_priority_theoretical"] = [P.loc[g, "class_theoretical_atlas"] if g in P.index else "" for g in A.claimed]
A["claimed_tier"] = [P.loc[g, "tier"] if g in P.index else "" for g in A.claimed]
A["L_mass_high_gel"] = A.claimed_priority_gel == "high"
A["L_antibody_weak_claimed"] = [weak(g) for g in A.claimed]
A["source_within_10pct"] = A.within_10pct.astype(bool)
A["source_listed_as_antibody_rich_neighbour"] = A.source_within_10pct & (A.rank_by_antibodies <= 5)
A["source_top10pct_by_antibodies"] = [P.loc[g, "ab_rank_pct"] <= 0.10 if g in P.index else False for g in A.source]
A["source_ranked_top1pct_model"] = A.rank_pct <= 0.01
A["source_ranked_top5pct_model"] = A.rank_pct <= 0.05
A["source_is_loading_control"] = A.source_is_marker.astype(bool)
A = A.rename(columns={"rank": "source_rank_model_all_features", "rank_pct": "source_rank_pct_model"})
A.to_csv(OUT / "relabelling_pairs.tsv", sep="\t", index=False)

# B. claims in cell lines that cannot express the protein
fl = pd.read_csv(R / "36_neural_expected_expression/documented_combinations_flags.tsv", sep="\t")
sc = pd.read_csv(R / "32_claim_scenarios/scenarios.tsv", sep="\t")
dep = sc[sc.family.str.startswith("A ")][["gene", "line", "weight", "flag_trained", "flag_neural"]].copy()
dep["key"] = dep.gene.str.upper() + "|" + dep.line.str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
fl["key"] = fl.gene.str.upper() + "|" + fl.line.str.upper().str.replace(r"[^A-Z0-9]", "", regex=True)
B = fl.merge(dep[["key", "flag_trained", "flag_neural"]], on="key", how="left")
assert B.flag_trained.notna().all() and len(B) == 25, B[B.flag_trained.isna()][["gene", "line"]]
B["priority_gel"] = [P.loc[g, "class_apparent_atlas"] for g in B.gene]
B["tier"] = [P.loc[g, "tier"] for g in B.gene]
B["L_mass_high_gel"] = B.priority_gel == "high"
B["L_antibody_weak"] = [weak(g) for g in B.gene]
B["L_rna_below_1"] = B["flag: RNA level (label-free)"].astype(bool)
B["L_trained_model"] = B.flag_trained.astype(bool); B["L_neural_check"] = B.flag_neural.astype(bool)
B["decision_rule_eq24"] = B.L_trained_model | B.L_neural_check
cc = json.load(open(R / "46_cell_line_contamination/summary.json"))
B.drop(columns=["key"]).to_csv(OUT / "cell_line_claims.tsv", sep="\t", index=False)

# C. the 13 case proteins of the submitted mapping
C13 = pd.read_csv(R / "03_negative_controls/case_proteins_paper_13_genes.tsv", sep="\t")[["gene", "mw_kda", "priority"]]
C13["priority_gel"] = [P.loc[g, "class_apparent_atlas"] for g in C13.gene]; C13["tier"] = [P.loc[g, "tier"] for g in C13.gene]
C13.to_csv(OUT / "case_proteins_13.tsv", sep="\t", index=False)

# reference sets: literature-weighted unselected claims and the whole proteome
D = sc[sc.family.str.startswith("D ")]
Dg = [g for g in D.gene if g in P.index]
ref_lit = lambda f: float(np.mean([f(g) for g in Dg]))
ref_prot = lambda col, vals: float(P[col].isin(vals).mean())

def row(src, layer, k, n, note=""):
    return dict(source=src, layer=layer, detected=int(k), total=int(n), pct=round(100 * k / n, 1) if n else np.nan, note=note)
S = []
nA = len(A)
S += [row(f"A. Relabelling pairs (ORI and journal notices; {nA} claimed-to-source pairs, {A.document_id.nunique()} documents)", "Mass: claimed protein in a high-priority neighbourhood (gel masses)", A.L_mass_high_gel.sum(), nA),
      row("A", "Mass: source within ±10% of the claimed mass (listed among candidates)", A.source_within_10pct.sum(), nA),
      row("A", "Antibody: claimed protein without an antibody supported for western blotting (T0–T2)", A.L_antibody_weak_claimed.sum(), nA),
      row("A", "Antibody: source in the top 10% of proteins by catalogued antibodies", A.source_top10pct_by_antibodies.sum(), nA),
      row("A", "Antibody: source within ±10% and among the five most antibody-rich neighbours shown", A.source_listed_as_antibody_rich_neighbour.sum(), nA),
      row("A", "Context: source is a common loading control", A.source_is_loading_control.sum(), nA),
      row("A", "Source-ranking model (all features; leave-one-document-out): true source in top 1% of ~20,000", A.source_ranked_top1pct_model.sum(), nA),
      row("A", "Source-ranking model: true source in top 5%", A.source_ranked_top5pct_model.sum(), nA),
      row("A", "Sample: expression in the claimed cell line", 0, nA, "not applicable: the documents rarely give the cell line, and a relabelled band does not depend on the cell line")]
w = B.n_claims
for lab, col in [("Mass: claimed protein in a high-priority neighbourhood (gel masses)", "L_mass_high_gel"),
                 ("Antibody: claimed protein without an antibody supported for western blotting (T0–T2)", "L_antibody_weak"),
                 ("Sample: RNA below 1 nTPM in the claimed line", "L_rna_below_1"), ("Sample: trained claim model (held-out protein)", "L_trained_model"),
                 ("Sample: neural expected-expression check (label-free)", "L_neural_check"), ("Decision rule of the Explorer (Eq. 24: either expression check)", "decision_rule_eq24")]:
    S.append(row("B. Proteins claimed in cell lines that cannot express them (S. David; 25 combinations, 230 claims)", lab, B[col].sum(), 25,
                 f"{100 * w[B[col]].sum() / w.sum():.0f}% of the 230 claims"))
S.append(row("B", "Cell line registered as misidentified or contaminated (Cellosaurus)", len(cc.get("claim_lines_problematic") or []), 25,
             "no claim was made in a problematic line; these claims concern genetic deletions or silencing in correctly identified lines"))
S += [row("C. Proteins of the 13 documented substitution cases of the submitted mapping", "Mass: high-priority neighbourhood (theoretical masses)", (C13.priority == "high").sum(), 13),
      row("C", "Mass: high-priority neighbourhood (gel masses)", (C13.priority_gel == "high").sum(), 13),
      row("C", "Antibody: no antibody supported for western blotting (T0–T2)", C13.tier.isin(["T0", "T1", "T2"]).sum(), 13)]
LS = pd.DataFrame(S); LS.to_csv(OUT / "layer_summary.tsv", sep="\t", index=False)

# antibody-only rules (mass and expression ignored)
dist_claimed = sorted(set(A.claimed)); dist_src = sorted(set(A.source))
lit_weak, lit_nv = ref_lit(weak), ref_lit(nv)
def rr(name, doc_rate, ref_rate, ref_name, n_doc):
    return dict(rule=name, documented_rate_pct=round(100 * doc_rate, 1), n_documented=n_doc, reference=ref_name, reference_rate_pct=round(100 * ref_rate, 1),
                likelihood_ratio=round(doc_rate / ref_rate, 2) if ref_rate else np.nan)
AB = [rr("Claimed protein without an antibody supported for western blotting (T0–T2): relabelling pairs", A.L_antibody_weak_claimed.mean(), lit_weak, "400 literature-weighted claims", nA),
      rr("Same rule: distinct claimed proteins of the relabelling pairs", np.mean([weak(g) for g in dist_claimed]), ref_prot("tier", ["T0", "T1", "T2"]), "all human proteins", len(dist_claimed)),
      rr("Same rule: cell-line claims (claim-weighted)", float(w[B.L_antibody_weak].sum() / w.sum()), lit_weak, "400 literature-weighted claims", 230),
      rr("Claimed protein without an independently validated antibody (T0–T3): relabelling pairs", float(np.mean([nv(g) for g in A.claimed])), lit_nv, "400 literature-weighted claims", nA),
      rr("Source in the top 10% of proteins by catalogued antibodies: distinct relabelling sources", float(np.mean([P.loc[g, "ab_rank_pct"] <= 0.10 for g in dist_src if g in P.index])), 0.10, "all human proteins (by definition)", len(dist_src))]
ABdf = pd.DataFrame(AB); ABdf.to_csv(OUT / "antibody_only_rules.tsv", sep="\t", index=False)

summary = dict(n_relabelling_pairs=nA, n_relabelling_documents=int(A.document_id.nunique()), n_distinct_claimed=len(dist_claimed), n_distinct_sources=len(dist_src),
               evidence_classes=A.evidence_class.value_counts().to_dict(), n_cell_line_combinations=25, n_cell_line_claims=int(w.sum()),
               layer_summary=S, antibody_only=AB, literature_reference_n=len(Dg))
json.dump(summary, open(OUT / "summary.json", "w"), indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x))
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 110)
print(LS.to_string(index=False)); print(ABdf.to_string(index=False))
print(A[["claimed", "source", "evidence_class", "claimed_priority_gel", "claimed_tier", "source_within_10pct", "source_is_loading_control", "source_top10pct_by_antibodies", "source_rank_model_all_features"]].to_string(index=False))
print(B[["gene", "line", "n_claims", "priority_gel", "tier", "L_rna_below_1", "L_trained_model", "L_neural_check", "decision_rule_eq24"]].to_string(index=False))
