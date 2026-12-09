"""Step 48: isoforms and post-translational modifications, counting only forms that were detected (not everything that is annotated).

A. PTMs: UniProt (reviewed human, REST 30 Nov 2026; inputs/uniprot_features_round9/human_reviewed_ptm.tsv). Only sites with experimental evidence are counted:
   ECO:0000269 (experimental evidence, manual assertion) or ECO:0007744 (large-scale mass-spectrometry evidence). Sites asserted by similarity (ECO:0000250),
   sequence analysis (ECO:0000255) or curator inference (ECO:0000305), and sites observed only during microbial infection or in vitro, and non-enzymatic glycation sites, are excluded.
   Classes with a potentially visible effect on SDS-PAGE: N-linked and O-linked glycosylation, lipidation, ubiquitin/SUMO conjugation (isopeptide cross-links);
   phosphorylation is counted separately (small mass, occasional mobility shift). Test: migration shift (PUMBA, step 22/24) by PTM class.
B. Isoforms: PeptideAtlas human build 607 (January 2026; bulk tables protein_identification.tsv and biosequence.tsv, read by HTTP range from the published
   zip; inputs/peptideatlas/). An isoform counts as detected only if PeptideAtlas classifies it as 'canonical' or 'noncore-canonical' (the most probable
   protein of its ProteinProphet group, or sharing fewer than 80% of its peptides with any canonical protein; build criteria follow the HPP guidelines)
   and it has at least two distinct peptides. 'Possibly distinguished' isoforms (not canonical, but needed to explain all observed peptides) are reported
   separately as possible, not as detected; 'marginally distinguished', 'indistinguishable', 'subsumed', 'NTT-subsumed', 'weak', 'insufficient evidence'
   and 'representative' entries are not counted. Annotated-but-undetected isoforms are reported only for comparison.
Outputs: results/48_isoforms_ptms/ (per-protein table, detected isoforms with masses, summary).
"""
import sys, json, re, gzip, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import load_atlas, REV, RES
OUT = RES / "48_isoforms_ptms"; OUT.mkdir(parents=True, exist_ok=True)
EXP = ("ECO:0000269", "ECO:0007744")
U = pd.read_csv(REV / "inputs/uniprot_features_round9/human_reviewed_ptm.tsv", sep="\t", dtype=str).fillna("")
def sites(field, kind):
    out = []
    for m in re.finditer(kind + r" (\d+)(?:\.\.(\d+))?;\s*/note=\"([^\"]*)\";\s*/evidence=\"([^\"]*)\"", field):
        note, ev = m.group(3), m.group(4)
        if "Microbial infection" in note or "in vitro" in note: continue
        if "glycation" in note.lower(): continue          # non-enzymatic glycation (e.g. 'N-linked (Glc) (glycation) lysine' on albumin) is not glycosylation
        if not any(e in ev for e in EXP): continue
        out.append(note)
    return out
rows = []
for r in U.itertuples(index=False):
    mod, glyc, lip, xl = sites(r[2], "MOD_RES"), sites(r[3], "CARBOHYD"), sites(r[4], "LIPID"), sites(r[5], "CROSSLNK")
    rows.append(dict(accession=r[0], gene=r[1], n_phospho=sum(n.startswith("Phospho") for n in mod), n_N_glyc=sum("N-linked" in n for n in glyc),
                     n_O_glyc=sum("O-linked" in n for n in glyc), n_lipid=len(lip), n_ubl=sum(("ubiquitin" in n.lower() or "sumo" in n.lower()) for n in xl),
                     n_other_mod=sum(not n.startswith("Phospho") for n in mod)))
T = pd.DataFrame(rows)
df = load_atlas("human")[["accession", "gene_primary", "mw_kda"]]
T = df.merge(T, on="accession", how="left").fillna({c: 0 for c in ["n_phospho", "n_N_glyc", "n_O_glyc", "n_lipid", "n_ubl", "n_other_mod"]})
# migration shift (measured PUMBA proteins)
obs = pd.read_csv(RES / "22_observed_mw/protein_level_observed_vs_theoretical.tsv", sep="\t")
obs = obs[["acc", "obs"]].rename(columns={"acc": "accession", "obs": "obs_kda"})   # step 22: reproducibly measured PUMBA mass
T = T.merge(obs, on="accession", how="left"); T["D_pct"] = 100 * (T.obs_kda / T.mw_kda - 1)
def cls_stats(mask, label):
    m = T[mask & T.obs_kda.notna()]
    return dict(group=label, n=len(m), median_D_pct=float(m.D_pct.median()) if len(m) else np.nan, pct_heavier_gt10=100 * float((m.D_pct > 10).mean()) if len(m) else np.nan,
                pct_lighter_gt10=100 * float((m.D_pct < -10).mean()) if len(m) else np.nan)
G = [cls_stats(T.n_N_glyc == 0, "no experimental N-glycosylation site"), cls_stats(T.n_N_glyc >= 1, ">=1 experimental N-glycosylation site"),
     cls_stats(T.n_N_glyc >= 3, ">=3 experimental N-glycosylation sites"), cls_stats(T.n_O_glyc >= 3, ">=3 experimental O-glycosylation sites"),
     cls_stats(T.n_lipid >= 1, ">=1 experimental lipidation"), cls_stats(T.n_ubl >= 1, ">=1 experimental ubiquitin/SUMO site"),
     cls_stats(T.n_phospho >= 20, ">=20 experimental phosphosites"), cls_stats((T.n_phospho == 0) & (T.n_N_glyc == 0) & (T.n_O_glyc == 0) & (T.n_lipid == 0) & (T.n_ubl == 0), "no experimental PTM of these classes")]
pd.DataFrame(G).to_csv(OUT / "migration_shift_by_ptm_class.tsv", sep="\t", index=False)
S = dict(source_ptm="UniProt reviewed human (REST, 30 Nov 2026); experimental evidence only (ECO:0000269, ECO:0007744)",
         n_proteins=len(T), pct_any_experimental_ptm=100 * float(((T.n_phospho + T.n_N_glyc + T.n_O_glyc + T.n_lipid + T.n_ubl + T.n_other_mod) > 0).mean()),
         pct_with_phospho=100 * float((T.n_phospho > 0).mean()), pct_with_N_glyc=100 * float((T.n_N_glyc > 0).mean()), pct_with_O_glyc=100 * float((T.n_O_glyc > 0).mean()),
         pct_with_lipid=100 * float((T.n_lipid > 0).mean()), pct_with_ubl=100 * float((T.n_ubl > 0).mean()), shift_by_class=G)
# B. detected isoforms (PeptideAtlas)
PA = REV / "inputs/peptideatlas"
if (PA / "biosequence.tsv").exists():
    # the bulk table has one more field than its header in most rows (an unnamed column after record_status), so fields are located relative to
    # date_created: biosequence_id is the next field and biosequence_seq the seventh after it; only UniProt-style names are kept
    _D = re.compile(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$"); _U = re.compile(r"^[OPQ][0-9][A-Z0-9]{3}[0-9](-\d+)?$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9](-\d+)?$")
    _rows = []
    with open(PA / "biosequence.tsv", encoding="utf-8", errors="replace") as fh:
        fh.readline()
        for line in fh:
            F = line.rstrip("\n").split("\t")
            if not _U.match(F[0]): continue
            k = next((i for i in range(3, min(len(F), 12)) if _D.match(F[i])), None)
            if k is None or len(F) <= k + 7: continue
            _rows.append((F[k + 1], F[0], F[k + 7]))
    B = pd.DataFrame(_rows, columns=["biosequence_id", "biosequence_name", "biosequence_seq"])
    PI = pd.read_csv(PA / "protein_identification.tsv", sep="\t", usecols=["biosequence_id", "presence_level_id", "n_distinct_peptides", "sequence_coverage"], dtype=str)
    PL = pd.read_csv(PA / "protein_presence_level.tsv", sep="\t", dtype=str).set_index("protein_presence_level_id").level_name
    PI["level"] = PI.presence_level_id.map(PL); PI = PI.merge(B, on="biosequence_id", how="left")
    iso = PI[PI.biosequence_name.str.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]-\d+$|^[A-NR-Z][0-9][A-Z][A-Z0-9]{2}[0-9]-\d+$", na=False)].copy()
    DET = {"canonical", "noncore-canonical"}
    iso["n_pep"] = pd.to_numeric(iso.n_distinct_peptides, errors="coerce").fillna(0)
    iso["detected"] = iso.level.isin(DET) & (iso.n_pep >= 2)
    iso["possible"] = (iso.level == "possibly_distinguished") & ~iso.detected
    AAM = dict(A=71.0788, R=156.1875, N=114.1038, D=115.0886, C=103.1388, E=129.1155, Q=128.1307, G=57.0519, H=137.1411, I=113.1594, L=113.1594, K=128.1741, M=131.1926,
               F=147.1766, P=97.1167, S=87.0782, T=101.1051, W=186.2132, Y=163.1760, V=99.1326, U=150.0388, O=237.3018)
    def mass(s): return (sum(AAM.get(c, 110.0) for c in str(s)) + 18.015) / 1000 if isinstance(s, str) and s else np.nan
    if "biosequence_seq" in iso.columns: iso["mass_kda"] = iso.biosequence_seq.map(mass)
    iso["canonical_acc"] = iso.biosequence_name.str.split("-").str[0]
    cm = dict(zip(df.accession, df.mw_kda)); iso["canonical_mass_kda"] = iso.canonical_acc.map(cm)
    iso = iso[iso.canonical_acc.isin(cm)]
    iso["delta_pct"] = 100 * (iso.mass_kda / iso.canonical_mass_kda - 1)
    iso.drop(columns=[c for c in ["biosequence_seq"] if c in iso.columns]).to_csv(OUT / "peptideatlas_isoforms.tsv", sep="\t", index=False)
    d = iso[iso.detected]
    S.update(source_isoforms="PeptideAtlas human build 607 (January 2026); detected = canonical or noncore-canonical with >=2 distinct peptides; possibly distinguished reported separately",
             n_isoforms_possible=int(iso.possible.sum()),
             n_isoform_entries_in_build=int(len(iso)), n_isoforms_detected=int(len(d)), n_genes_with_detected_isoform=int(d.canonical_acc.nunique()),
             pct_isoform_entries_detected=100 * float(iso.detected.mean()) if len(iso) else np.nan,
             n_detected_isoforms_mass_differs_gt10pct=int((d.delta_pct.abs() > 10).sum()), n_genes_detected_isoform_gt10pct=int(d[d.delta_pct.abs() > 10].canonical_acc.nunique()),
             levels=iso.level.value_counts().to_dict())
    T["detected_isoforms"] = T.accession.map({a: ";".join(f"{n}:{m:.1f}" for n, m in zip(g.biosequence_name, g.mass_kda)) for a, g in d.groupby("canonical_acc")})
T.to_csv(OUT / "protein_ptm_isoform_evidence.tsv", sep="\t", index=False)
(OUT / "summary.json").write_text(json.dumps(S, indent=1, default=str)); print(json.dumps(S, indent=1, default=str))
def _flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, p + str(k) + ".")
        else: yield (p + str(k), json.dumps(v) if isinstance(v, list) else v)
pd.DataFrame(list(_flat(S)), columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)
