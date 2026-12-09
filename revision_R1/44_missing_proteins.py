"""Step 44: 'missing proteins', human proteins without protein-level evidence (UniProt protein existence PE2-PE4; the Human Proteome
Project's missing proteins, Baker et al. 2017 Nat Commun 8:14271). A western blot that claims such a protein is notable: the protein has never been confirmed
by mass spectrometry or other protein-level evidence in UniProt, so the antibody's specificity carries the whole claim.

Data: UniProt REST (30 Nov 2026), field 'Protein existence' for the human reference proteome (inputs/uniprot_features_round9/human_pe_lcr.tsv); antibody counts
from step 41; HPA western-blot verification; atlas priority classes; documented relabelling pairs and the 230 'impossible protein' claims.
Outputs: results/44_missing_proteins/ (per-protein PE level, summary).
"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import load_atlas, REV, RES
OUT = RES / "44_missing_proteins"; OUT.mkdir(parents=True, exist_ok=True)
U = pd.read_csv(REV / "inputs/uniprot_features_round9/human_pe_lcr.tsv", sep="\t", dtype=str).fillna("")
PE = {"Evidence at protein level": 1, "Evidence at transcript level": 2, "Inferred from homology": 3, "Predicted": 4, "Uncertain": 5}
U["pe"] = U["Protein existence"].map(PE)
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
pe = dict(zip(U.Entry, U.pe)); byg = U.assign(G=U["Gene Names (primary)"].str.upper()).sort_values("pe").drop_duplicates("G").set_index("G").pe
df["pe"] = [pe.get(a, np.nan) for a in df.accession]
df.loc[df.pe.isna(), "pe"] = df.loc[df.pe.isna(), "g"].map(byg)
df["pe"] = df.pe.fillna(4).astype(int)
A = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")[["accession", "antibodies", "hpa_wb_supported"]]
df = df.merge(A, on="accession", how="left")
df["missing"] = df.pe.between(2, 4)
df[["accession", "gene_primary", "mw_kda", "audit_priority", "pe", "missing", "antibodies", "hpa_wb_supported"]].to_csv(OUT / "protein_existence.tsv", sep="\t", index=False)
P = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t"); P = P[P.evidence_class.isin(["label_corrected", "source_image_label"])]
G = df.drop_duplicates("g").set_index("g")
claims = pd.read_excel(REV / "inputs/impossible_proteins/supplementary_file_1.xlsx")
PM = {"VHL": "VHL", "STK11": "STK11", "STAT3": "STAT3", "PTEN": "PTEN", "ATG5": "ATG5", "BAX": "BAX", "caspase-3": "CASP3", "p16-INK4a": "CDKN2A", "p53": "TP53", "E-cadherin": "CDH1"}
m = df[df.missing]
S = dict(source="UniProt protein existence (REST, 30 Nov 2026), human reference proteome as in the atlas",
         n_proteins=len(df), counts_by_pe={int(k): int(v) for k, v in df.pe.value_counts().sort_index().items()},
         n_missing_pe2_4=int(df.missing.sum()), pct_missing=100 * float(df.missing.mean()),
         missing_pct_with_any_antibody=100 * float((m.antibodies > 0).mean()), missing_median_antibodies=float(m.antibodies.median()),
         pe1_median_antibodies=float(df[df.pe == 1].antibodies.median()),
         missing_pct_hpa_wb_supported=100 * float((m.hpa_wb_supported > 0).mean()), pe1_pct_hpa_wb_supported=100 * float((df[df.pe == 1].hpa_wb_supported > 0).mean()),
         missing_pct_in_high_priority=100 * float((m.audit_priority == "high").mean()), all_pct_in_high_priority=100 * float((df.audit_priority == "high").mean()),
         documented_pairs_all_pe1=bool(all(G.pe.get(x.upper(), 1) == 1 for x in list(P.claimed) + list(P.source))),
         documented_pairs_n_proteins=int(len(set(P.claimed.str.upper()) | set(P.source.str.upper()))),
         impossible_claims_proteins_pe=sorted({f"{g}:PE{int(G.pe.get(g, 0))}" for g in claims.protein.map(PM)}))
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
def _flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, p + str(k) + ".")
        else: yield (p + str(k), v if not isinstance(v, list) else "; ".join(map(str, v)))
pd.DataFrame(list(_flat(S)), columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)
