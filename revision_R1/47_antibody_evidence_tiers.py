"""Step 47: antibody-evidence tiers. Not all 20,652 human proteins of the atlas have antibodies validated for western blotting, so proteins are
grouped by antibody validation, following the renewable-antibody coverage study and Uhlén et al. 2016.

Each protein is assigned the highest tier it reaches (tiers are cumulative evidence levels, not quality judgements of a particular antibody):
  T0  no antibody catalogued (no Antibodypedia entry via UniProt, no Antibody Registry record (step 57), no HPA test, no YCharOS test)
  T1  antibodies catalogued only (Antibodypedia or Antibody Registry; no western-blot test in HPA or YCharOS)
  T2  tested for western blotting without support (HPA 'uncertain' only, or YCharOS 'limited support'/'not supportive' only)
  T3  western blot supported at the predicted size (HPA 'supported': band at the predicted size, +/-20%)
  T4  independently validated for western blotting: HPA 'enhanced' validation (genetic, orthogonal, independent-antibody, recombinant-expression or capture-MS
      strategies; Edfors et al. 2018, after Uhlén et al. 2016) or a 'supportive' YCharOS knockout characterisation (Ayoubi et al. 2023)
Data: step 41 (Antibodypedia counts), inputs/antibody_groundtruth/wb_validated_antibody_targets.tsv (HPA v26), inputs/antibody_manual/oga (YCharOS calls).
Outputs: results/47_antibody_tiers/ (per protein, by priority class, case sets, summary).
"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import load_atlas, REV, RES
OUT = RES / "47_antibody_tiers"; OUT.mkdir(parents=True, exist_ok=True)
df = load_atlas("human")[["accession", "gene_primary", "mw_kda", "audit_priority"]].copy(); df["g"] = df.gene_primary.fillna("").str.upper()
A = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")[["accession", "antibodies", "is_marker_b"]]
df = df.merge(A, on="accession", how="left")
RG = RES / "57_antibody_registry/protein_registry_antibodies.tsv"   # full Antibody Registry export (step 57)
df["registry_antibodies"] = df.accession.map(pd.read_csv(RG, sep="\t").set_index("accession").registry_antibodies) if RG.exists() else 0
df["registry_antibodies"] = df.registry_antibodies.fillna(0).astype(int)
H = pd.read_csv(REV / "inputs/antibody_groundtruth/wb_validated_antibody_targets.tsv", sep="\t", dtype=str).fillna("")
H = H[H.source.str.startswith("HPA")].drop_duplicates("uniprot_accession").set_index("uniprot_accession")
st = df.accession.map(H.wb_verification_statuses).fillna("")
O = pd.read_csv(REV / "inputs/antibody_manual/oga/oga_antibodies_flat.tsv", sep="\t", dtype=str).fillna(""); O["G"] = O.gene.str.upper()
og = O[O.oga_support_WB != "not_tested"].groupby("G").oga_support_WB.apply(set)
ycs = df.g.map(lambda g: "supportive" in og.get(g, set())); yct = df.g.map(lambda g: len(og.get(g, set())) > 0)
hpa_enh, hpa_sup, hpa_tested = st.str.contains("enhanced"), st.str.contains("supported"), st != ""
tier = np.select([hpa_enh | ycs, hpa_sup, hpa_tested | yct, (df.antibodies.fillna(0) > 0) | (df.registry_antibodies > 0)], ["T4", "T3", "T2", "T1"], default="T0")
tier_wo_registry = np.select([hpa_enh | ycs, hpa_sup, hpa_tested | yct, df.antibodies.fillna(0) > 0], ["T4", "T3", "T2", "T1"], default="T0")
df["tier"] = tier
NAMES = {"T0": "no antibody catalogued", "T1": "catalogued only", "T2": "WB-tested, not supported", "T3": "WB-supported at predicted size", "T4": "independently validated for WB"}
df[["accession", "gene_primary", "mw_kda", "audit_priority", "antibodies", "registry_antibodies", "tier"]].to_csv(OUT / "protein_antibody_tiers.tsv", sep="\t", index=False)
def dist(m): v = df.loc[m, "tier"].value_counts(); return {t: int(v.get(t, 0)) for t in NAMES}
pe = pd.read_csv(RES / "44_missing_proteins/protein_existence.tsv", sep="\t").set_index("accession").pe if (RES / "44_missing_proteins/protein_existence.tsv").exists() else None
P = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t"); P = P[P.evidence_class.isin(["label_corrected", "source_image_label"])]
claims = {"VHL", "STK11", "STAT3", "PTEN", "ATG5", "BAX", "CASP3", "CDKN2A", "TP53", "CDH1"}
S = dict(definitions=NAMES, all=dist(df.index == df.index),
         by_priority={c: dist(df.audit_priority == c) for c in ("high", "elevated", "routine")},
         markers=dist(df.is_marker_b.fillna(False).astype(bool)),
         documented_sources=dist(df.g.isin(set(P.source.str.upper()))), documented_claimed=dist(df.g.isin(set(P.claimed.str.upper()))),
         impossible_claim_proteins=dist(df.g.isin(claims)),
         missing_proteins=dist(df.accession.map(pe).between(2, 4)) if pe is not None else None,
         pct_T4=100 * float((df.tier == "T4").mean()), pct_T3plus=100 * float(df.tier.isin(["T3", "T4"]).mean()), pct_T0=100 * float((df.tier == "T0").mean()),
         T0_without_registry=int((tier_wo_registry == "T0").sum()), moved_T0_to_T1_by_registry=int(((tier_wo_registry == "T0") & (tier == "T1")).sum()))
# neighbours within +-10% of each protein that are independently validated (T4): the realistic, checkable alternatives
mw = df.mw_kda.to_numpy(); t4 = (df.tier == "T4").to_numpy(); o = np.argsort(mw); sm = mw[o]; c4 = np.concatenate([[0], np.cumsum(t4[o])])
lo = np.searchsorted(sm, 0.9 * mw, "left"); hi = np.searchsorted(sm, 1.1 * mw, "right")
df["n_window"] = hi - lo - 1; df["n_window_T4"] = c4[hi] - c4[lo] - t4.astype(int)
S.update(median_window=float(df.n_window.median()), median_window_T4=float(df.n_window_T4.median()))
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
rows = [(k, json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in S.items()]
pd.DataFrame(rows, columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)
