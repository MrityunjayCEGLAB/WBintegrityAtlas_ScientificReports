"""Step 52c: per-protein antibody categories for all 20,652 human proteins (accession set of step 47).

Columns: catalogued antibodies (Antibodypedia via UniProt, step 41); western-blot-validated antibodies per source:
  HPA        antibodies with WB verification 'supported' or 'enhanced' (HPA v26 XML; inputs/antibody_groundtruth, as in steps 17/47)
  YCharOS    antibodies with official WB call 'supportive' (onlygoodantibodies.co.uk flat file; as in step 47)
  ENCODE     antibody products with a 'compliant' immunoblot or IP-western characterisation (step 52a)
  PCRP       PCRP mAbs with a positive immunoblot (WB) call in Venkataraman et al. 2018 Supp. Table 8 (step 52b)
  CPTC       UniProt CPTC cross-reference (catalogued in the CPTC portal; WB status NOT obtained -> not counted as validated)
  AbMiner    antibodies with a 'Single' band in the NCI-60 pool (2001-2003; historical lots; reported separately, not counted)
Distinct total: antibodies from different sources are merged when they share an RRID, an HPA/CAB identifier, a PCRP/CDI clone identifier,
or the same (vendor, catalogue number); union-find within each protein.
2-D category: availability bin (0, 1-9, 10-99, 100-999, >=1000 catalogued) x WB-validated bin (0, 1, 2-4, >=5 distinct antibodies).
Outputs: results/52_antibody_validation_datasets/protein_antibody_categories.tsv, category_matrix.tsv, summary.json (merges 52a/52b summaries)."""
import sys, json, re, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import REV, RES
OUT = RES / "52_antibody_validation_datasets"
T = pd.read_csv(RES / "47_antibody_tiers/protein_antibody_tiers.tsv", sep="\t")  # accession, gene_primary, mw_kda, audit_priority, antibodies, tier
acc_set = set(T.accession); sym2acc = {}
for a, g in zip(T.accession, T.gene_primary.fillna("")):
    if g: sym2acc.setdefault(g.upper(), a)

def norm(s): return re.sub(r"[^A-Z0-9]", "", str(s).upper())
def vendor(s):
    s = re.sub(r"[^a-z ]", " ", str(s).lower()).split()
    return s[0] if s else ""
def keys(catalog=None, vend=None, rrid=None):
    k = set()
    for r in re.split(r"[;|,\s]+", str(rrid or "")):
        if re.match(r"(?i)^(RRID:)?AB_\d+", r): k.add("RRID:" + norm(r.replace("RRID:", "")))
    c = str(catalog or "").strip()
    if re.match(r"(?i)^(HPA|CAB)\d{6}", c): k.add("HPA:" + norm(c)[:9])
    elif re.match(r"^(R|JH|YP|PCRP-?)?\d+\.\d+\.\d+[A-H]\d+", c, re.I): k.add("CLONE:" + norm(c))
    elif c and c.lower() not in ("nan", "none", "unknown"): k.add(f"CAT:{vendor(vend)}|{norm(c)}")
    return frozenset(k)

items = []   # (accession, source, label, keys)
# HPA (v26 XML, as in steps 17 and 47): antibody IDs with WB verification 'supported' or 'enhanced'
W = pd.read_csv(REV / "inputs/antibody_groundtruth/wb_validated_antibody_targets.tsv", sep="\t", dtype=str).fillna("")
W = W[W.source.str.startswith("HPA") & (W.supported_antibody_ids != "")]
W["acc"] = [u if u in acc_set else sym2acc.get(g.upper(), "") for u, g in zip(W.uniprot_accession, W.gene_symbol)]
W = W[W.acc != ""]
hpa_seen = set()
for r in W.itertuples():
    for ab in r.supported_antibody_ids.split(";"):
        if ab and (r.acc, ab) not in hpa_seen:
            hpa_seen.add((r.acc, ab)); items.append((r.acc, "hpa", ab, keys(ab, "atlas")))
hpa_enh_acc = set(W.loc[W.wb_verification_statuses.str.contains("enhanced"), "acc"])
# YCharOS (official WB calls)
O = pd.read_csv(REV / "inputs/antibody_manual/oga/oga_antibodies_flat.tsv", sep="\t", dtype=str).fillna("")
O = O[O.oga_support_WB == "supportive"]
for r in O.itertuples():
    a = sym2acc.get(r.gene.upper())
    if a: items.append((a, "ycharos", f"{r.supplier} {r.antibody_name}", keys(r.antibody_name, r.supplier, r.rrid)))
# ENCODE (compliant immunoblot or IP-western)
C = pd.read_csv(OUT / "encode_characterisations_human.tsv", sep="\t", dtype=str).fillna("")
C = C[(C.status4 == "compliant") & C.method.isin(["immunoblot", "immunoprecipitation"]) & (C.accession != "")]
for r in C.drop_duplicates(["accession", "source", "product_id"]).itertuples():
    items.append((r.accession, "encode", f"{r.source} {r.product_id}", keys(r.product_id, r.source, r.rrid)))
# PCRP (positive immunoblot call)
P8 = pd.read_csv(OUT / "pcrp_supp_table8_mabs.tsv", sep="\t", dtype=str).fillna("")
for r in P8[P8.WB == "True"].itertuples():
    if r.accession in acc_set: items.append((r.accession, "pcrp", r.name, keys(r.name, "cdi")))
I = pd.DataFrame(items, columns=["accession", "source", "label", "keys"])

# merge antibodies shared between sources: union-find over the identifier keys within each protein
def distinct(g):
    parent = list(range(len(g))); K = list(g["keys"])
    def f(i):
        while parent[i] != i: parent[i] = parent[parent[i]]; i = parent[i]
        return i
    first = {}
    for i, ks in enumerate(K):
        for k in ks:
            if k in first: parent[f(i)] = f(first[k])
            else: first[k] = i
    roots = [f(i) for i in range(len(K))]
    return len(set(roots)), roots
rows, merges = [], collections.Counter()
for a, g in I.groupby("accession"):
    g = g.reset_index(drop=True); n, roots = distinct(g)
    by = collections.defaultdict(set)
    for s, rt in zip(g.source, roots): by[rt].add(s)
    for v in by.values():
        if len(v) > 1: merges["+".join(sorted(v))] += 1
    rows.append(dict(accession=a, wb_validated_distinct=n, wb_validated_labels=";".join(f"{s}:{l}" for s, l in zip(g.source, g.label))))
D = pd.DataFrame(rows)
cnt = I.groupby(["accession", "source"]).size().unstack(fill_value=0)
df = T[["accession", "gene_primary", "mw_kda", "audit_priority", "tier"]].copy()
df["antibodypedia_antibodies"] = T.antibodies.fillna(0).astype(int)
for s in ("hpa", "ycharos", "encode", "pcrp"):
    df[f"wb_{s}"] = df.accession.map(cnt[s] if s in cnt else {}).fillna(0).astype(int)
df["hpa_enhanced_any"] = df.accession.isin(hpa_enh_acc).astype(int)  # protein-level: >=1 HPA antibody with enhanced WB validation
ab_avail = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t").set_index("accession")
df["cptc_catalogued"] = df.accession.map(ab_avail.cptc).fillna(0).astype(int)
AB = pd.read_csv(OUT / "abminer_per_protein_counts.tsv", sep="\t").set_index("accession")
df["abminer_single_band"] = df.accession.map(AB.abminer_single_band).fillna(0).astype(int)
df = df.merge(D, on="accession", how="left"); df["wb_validated_distinct"] = df.wb_validated_distinct.fillna(0).astype(int)
df["wb_validated_sum"] = df[["wb_hpa", "wb_ycharos", "wb_encode", "wb_pcrp"]].sum(1)
df["wb_validated_labels"] = df.wb_validated_labels.fillna("")
df["availability_bin"] = pd.cut(df.antibodypedia_antibodies, [-1, 0, 9, 99, 999, np.inf], labels=["0", "1-9", "10-99", "100-999", ">=1000"]).astype(str)
df["wb_bin"] = pd.cut(df.wb_validated_distinct, [-1, 0, 1, 4, np.inf], labels=["0", "1", "2-4", ">=5"]).astype(str)
df["category"] = "Ab " + df.availability_bin + " | WB " + df.wb_bin
def line(r):
    src = ", ".join(f"{n} {int(r[c])}" for n, c in [("HPA", "wb_hpa"), ("YCharOS", "wb_ycharos"), ("ENCODE", "wb_encode"), ("PCRP", "wb_pcrp")] if r[c] > 0)
    s = f"Antibodies: {r.antibodypedia_antibodies} catalogued (Antibodypedia); {r.wb_validated_distinct} distinct WB-validated" + (f" ({src})" if src else "")
    if r.wb_validated_distinct == 0 and r.antibodypedia_antibodies > 0: s += "; none independently shown to work in western blot - ask for validation data"
    if r.antibodypedia_antibodies == 0: s += "; no catalogued antibody - a specific band for this protein needs strong justification"
    return s + "."
df["explorer_line"] = df.apply(line, axis=1)
df.to_csv(OUT / "protein_antibody_categories.tsv", sep="\t", index=False)
M = pd.crosstab(df.availability_bin, df.wb_bin).reindex(index=["0", "1-9", "10-99", "100-999", ">=1000"], columns=["0", "1", "2-4", ">=5"]).fillna(0).astype(int)
M.to_csv(OUT / "category_matrix.tsv", sep="\t")

old = (df.wb_hpa + df.wb_ycharos) > 0; new = (df.wb_encode + df.wb_pcrp) > 0
S52 = dict(n_proteins=int(len(df)), category_matrix=M.to_dict(orient="index"),
           availability_bins=df.availability_bin.value_counts().to_dict(), wb_bins=df.wb_bin.value_counts().to_dict(),
           proteins_with_wb_validated={s: int((df[f"wb_{s}"] > 0).sum()) for s in ("hpa", "ycharos", "encode", "pcrp")},
           antibodies_counted={s: int(df[f"wb_{s}"].sum()) for s in ("hpa", "ycharos", "encode", "pcrp")},
           proteins_any_wb_validated=int((df.wb_validated_distinct > 0).sum()),
           proteins_wb_validated_hpa_or_ycharos_only_sources=int(old.sum()),
           proteins_added_by_encode_or_pcrp=int((new & ~old).sum()),
           proteins_added_by_encode=int(((df.wb_encode > 0) & ~old & ~(df.wb_pcrp > 0)).sum()), proteins_added_by_pcrp=int(((df.wb_pcrp > 0) & ~old & ~(df.wb_encode > 0)).sum()),
           distinct_vs_sum=dict(sum_all_sources=int(df.wb_validated_sum.sum()), distinct=int(df.wb_validated_distinct.sum()), cross_source_merges=dict(merges)),
           cptc_catalogued_proteins=int((df.cptc_catalogued > 0).sum()), abminer_single_band_proteins=int((df.abminer_single_band > 0).sum()),
           by_audit_priority={k: dict(n=int(len(g)), pct_any_wb=round(100 * float((g.wb_validated_distinct > 0).mean()), 1),
                                      pct_no_catalogued=round(100 * float((g.antibodypedia_antibodies == 0).mean()), 1)) for k, g in df.groupby("audit_priority")},
           crosstab_tier_vs_wbbin=pd.crosstab(df.tier, df.wb_bin).to_dict(orient="index"),
           explorer_suggestion=("Show one line per protein under the MW panel, e.g. '" + df.loc[df.gene_primary == "TP53", "explorer_line"].iloc[0] +
                                "' and colour the 2-D category badge; in candidate lists, sort/flag neighbours by WB-validated count so editors see which "
                                "alternatives could actually be detected by a validated antibody."),
           dedup_rule="Same antibody if it shares an RRID, an HPA/CAB ID, a PCRP/CDI clone ID, or (vendor, catalogue no.) across sources; union-find per protein.")
S = dict(step52c_categories=S52)
for f in ("summary_encode.json", "summary_pcrp_abminer_cptc.json"):
    p = OUT / f
    if p.exists(): S[f.replace("summary_", "").replace(".json", "")] = json.loads(p.read_text())
(OUT / "summary.json").write_text(json.dumps(S, indent=1, default=str))
print(json.dumps(S52, indent=1, default=str)); print(M)
