"""Step 51b: antibodies from other sources for the human proteins with no Antibodypedia entry.

Sources, for the 1,712 proteins whose Antibodypedia count (step 41) is zero:
  - Antibody Registry (RRIDs; step 51a): records whose target UniProt ID is the protein's accession or whose target name is its gene symbol;
  - Human Protein Atlas v26 antibodies (all HPA antibodies, not only the western-blot-tested ones; from the HPA XML parsed in step 45), by accession, else gene symbol;
  - CPTC monoclonal antibodies and ABCD sequenced antibodies (UniProt cross-references, step 41).
Steps 41 and 47 use the Antibodypedia counts; this table is used only by the Explorer and the command-line tool.
Outputs: results/51_other_antibody_sources/protein_other_antibody_sources.tsv (one row per protein, with the compact Explorer field 'abx'), summary.json."""
import json, re, sys, pathlib
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent)); from common import REV, RES
OUT = RES / "51_other_antibody_sources"; OUT.mkdir(parents=True, exist_ok=True)
A = pd.read_csv(RES / "41_antibody_availability/protein_antibody_availability.tsv", sep="\t")
Z = A[A.antibodies == 0].copy(); Z["G"] = Z.gene_primary.fillna("").str.upper()

R = pd.read_csv(REV / "inputs/antibody_manual/antibody_registry/registry_hits_for_antibodypedia_zero.tsv", sep="\t", dtype=str).fillna("")
clean = lambda s: re.sub(r"[;=|]", " ", str(s)).strip()
reg = {}
for acc, g in R.groupby("accession"):
    g = g.drop_duplicates("rrid")
    reg[acc] = dict(n=len(g), vendors=list(dict.fromkeys(clean(v) for v in g.vendor if v)), rrids=list(g.rrid), hpa_in_registry=int(g.catalog.str.match(r"HPA\d").sum()),
                    disc=int((g.discontinued != "").sum()))

# the full Antibody Registry export (step 57) replaces the capped API search where it finds more records
EX = RES / "57_antibody_registry/protein_registry_antibodies.tsv"
if EX.exists():
    E = pd.read_csv(EX, sep="\t", dtype={"registry_top_vendors": str, "registry_example_rrids": str}).fillna("").set_index("accession")
    for acc in Z.accession:
        if acc in E.index and E.at[acc, "registry_antibodies"] > reg.get(acc, {}).get("n", 0):
            e = E.loc[acc]; old = reg.get(acc, dict(hpa_in_registry=0, disc=0))
            reg[acc] = dict(n=int(e.registry_antibodies), vendors=[clean(v) for v in str(e.registry_top_vendors).split("|") if v], rrids=[r for r in str(e.registry_example_rrids).split("|") if r],
                            hpa_in_registry=old.get("hpa_in_registry", 0), disc=old.get("disc", 0))
H = pd.read_csv(RES / "45_immunogen_cross_reactivity/hpa_antibodies.tsv", sep="\t", dtype=str).fillna("")
He = H.assign(u=H.uniprot.str.split(";")).explode("u")
by_acc = He.groupby("u").antibody.apply(lambda s: sorted(set(s))).to_dict()
by_gene = H.groupby(H.gene.str.upper()).antibody.apply(lambda s: sorted(set(s))).to_dict()

rows = []
for r in Z.itertuples():
    rg = reg.get(r.accession, dict(n=0, vendors=[], rrids=[], hpa_in_registry=0, disc=0))
    hpa = by_acc.get(r.accession) or by_gene.get(r.G) or []
    parts = []
    if rg["n"]: parts += [f"r={rg['n']}", "v=" + "|".join(rg["vendors"][:4]), "id=" + "|".join(rg["rrids"][:3])]
    if hpa: parts.append("h=" + "|".join(hpa))
    if r.cptc: parts.append("c=1")
    if r.abcd: parts.append("a=1")
    rows.append(dict(accession=r.accession, gene=r.gene_primary, registry_records=rg["n"], registry_discontinued=rg["disc"], registry_vendors="|".join(rg["vendors"]),
                     registry_rrids="|".join(rg["rrids"]), hpa_antibodies="|".join(hpa), cptc=int(r.cptc), abcd=int(r.abcd), any_other_source=bool(parts), abx=";".join(parts)))
T = pd.DataFrame(rows)
T.to_csv(OUT / "protein_other_antibody_sources.tsv", sep="\t", index=False)
seg = T.gene.fillna("").str.match(r"^(IG[HKL][VDJC]|TR[ABDG][VDJC])")         # immunoglobulin / T-cell receptor gene segments
S = dict(n_without_antibodypedia=len(T), n_with_any_other_source=int(T.any_other_source.sum()),
         n_registry=int((T.registry_records > 0).sum()), registry_records_total=int(T.registry_records.sum()), n_hpa=int((T.hpa_antibodies != "").sum()),
         hpa_antibodies_total=int(T.hpa_antibodies.str.split("|").map(lambda x: len([y for y in x if y])).sum()), n_cptc=int(T.cptc.sum()), n_abcd=int(T.abcd.sum()),
         n_still_none=int((~T.any_other_source).sum()), n_still_none_ig_tcr_segments=int((~T.any_other_source & seg).sum()),
         registry_vendors_top=pd.Series([v for x in T.registry_vendors for v in x.split("|") if v]).value_counts().head(10).to_dict(),
         note="Proteins without an Antibodypedia entry; Registry counts from the API search (step 51a) or, where larger, the full export (step 57). Step 47 tiers include the Registry export.")
pe = pd.read_csv(RES / "44_missing_proteins/protein_existence.tsv", sep="\t").set_index("accession").pe
S["still_none_by_pe"] = T[~T.any_other_source].accession.map(pe).value_counts().sort_index().to_dict()
S["still_none_by_pe"] = {f"PE{int(k)}": int(v) for k, v in S["still_none_by_pe"].items()}
json.dump(S, open(OUT / "summary.json", "w"), indent=1); print(json.dumps(S, indent=1))
