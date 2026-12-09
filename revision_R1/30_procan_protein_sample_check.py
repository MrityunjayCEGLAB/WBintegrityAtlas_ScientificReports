"""Step 30: protein-level sample check with ProCan-DepMapSanger (Goncalves et al. 2022 Cancer Cell 40:835; figshare 10.6084/m9.figshare.19345397,
CC BY 4.0; 949 cell lines x 8,498 proteins, DIA-MS).

Tests whether measured protein (instead of RNA) in the cell line used flags the 230 documented 'impossible protein' claims as well or better:
  protein flag = claimed protein not quantified in that line's ProCan proteome (missing = below detection), or in the lowest 10% of that protein's
                 intensities across lines;  RNA flag (step 18) = HPA nTPM < 1.
Compared on the claims whose cell line is in both resources.  Reference = the same proteins in all other ProCan lines, weighted to
the claim mix (as in step 18).  The deployed check remains RNA-based; ProCan is written out as an alternative evidence source that can be switched in.
Outputs: results/30_procan_sample_check/
"""
import sys, re, zipfile, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
out = RES / "30_procan_sample_check"; out.mkdir(parents=True, exist_ok=True)
PD = REV / "inputs/literature/goncalves2022_procan"
X = pd.read_csv(PD / "ProCan-DepMapSanger_protein_matrix_8498_averaged.txt", sep="\t", index_col=0)
mp = pd.read_csv(PD / "ProCan-DepMapSanger_mapping_file_averaged.txt", sep="\t")
X.columns = [c.split(";")[0] for c in X.columns]                       # UniProt accession
name_of = dict(zip(mp.Project_Identifier, mp.Cell_line)); X.index = [name_of.get(i, i) for i in X.index]
norm = lambda s: re.sub(r"[^A-Z0-9]", "", str(s).upper())
X["_n"] = [norm(i) for i in X.index]; X = X.groupby("_n").mean(numeric_only=True)
# cell lines are matched through Cellosaurus (Cell Model Passport IDs, which ProCan uses) as well as by name.
# Name matching alone misses, for example, ProCan '786-0' (= 786-O), 'C32' (HPA 'C32 [Human melanoma]') and 'EOL1CELL' (EoL-1). Only exact Cellosaurus/Cell Model Passport matches are used.
row_of_sidm = {s: norm(c) for s, c in zip(mp.SIDM, mp.Cell_line)}
CL = {}; cur = {}
for line in open(REV / "inputs/cellosaurus/cellosaurus.txt", encoding="utf-8", errors="ignore"):
    tag, val = line[:2], line[5:].rstrip("\n")
    if tag == "ID": cur = {"id": val, "sy": [], "sidm": [], "parents": []}
    elif tag == "AC": cur["ac"] = val
    elif tag == "SY": cur["sy"] += [s.strip() for s in val.split(";") if s.strip()]
    elif tag == "DR" and val.startswith("Cell_Model_Passport; "): cur["sidm"].append(val.split("; ")[1])
    elif tag == "HI": cur["parents"].append(val.split(" ! ")[0])
    elif line.startswith("//") and "ac" in cur: CL[cur["ac"]] = cur
by_id, by_sy = {}, {}
for ac, r in CL.items():
    by_id.setdefault(norm(r["id"]), set()).add(ac)
    for s in r["sy"]: by_sy.setdefault(norm(s), set()).add(ac)
children = {}
for ac, r in CL.items():
    for pa in r["parents"]: children.setdefault(pa, []).append(ac)
def cellosaurus_acc(name):
    for d in (by_id, by_sy):
        s = d.get(norm(name), set())
        if len(s) == 1: return next(iter(s))
    return None
def procan_row(name, acc=None):
    """Return (ProCan row, how matched) for an external cell-line name; row is None if the line is not in ProCan."""
    if norm(name) in X.index: return norm(name), "name"
    acc = acc or cellosaurus_acc(name)
    if not acc or acc not in CL: return None, "no Cellosaurus match"
    for s in CL[acc]["sidm"]:
        if row_of_sidm.get(s) in X.index: return row_of_sidm[s], "Cellosaurus/Cell Model Passport ID"
    return None, "not in ProCan"          # subclones are not substituted: some Cellosaurus 'children' are misidentified lines (e.g. PC-14 for PC-9)
ACC = {"VHL": "P40337", "STK11": "Q15831", "STAT3": "P40763", "PTEN": "P60484", "ATG5": "Q9H1Y0", "BAX": "Q07812", "CASP3": "P42574", "CDKN2A": "P42771", "TP53": "P04637", "CDH1": "P12830"}
claims = pd.read_csv(RES / "18_editorial_simulation/A_per_protein_cell_line.tsv", sep="\t")
claims["n_line"] = [procan_row(l)[0] or norm(l) for l in claims.cell_line]; claims["acc"] = claims.gene.str.upper().map(ACC)
in_pc = claims.n_line.isin(X.index) & claims.acc.isin(X.columns)
S = dict(procan_cell_lines=int(X.shape[0]), procan_proteins=int(X.shape[1]), claim_genes_quantified_in_procan=sorted(set(claims.acc[claims.acc.isin(X.columns)].map({v: k for k, v in ACC.items()}))),
         claims_total=int(claims.n_claims.sum()), claims_with_line_in_procan=int(claims.n_claims[claims.n_line.isin(X.index)].sum()),
         claims_compared=int(claims.n_claims[in_pc].sum()), claim_combinations_compared=int(in_pc.sum()))
C = claims[in_pc].copy(); w = C.n_claims.to_numpy(float)
def pflag(acc, line):
    v = X.at[line, acc]; col = X[acc].dropna()
    return bool(pd.isna(v) or v <= np.quantile(col, 0.10))
C["protein_flag"] = [pflag(a, l) for a, l in zip(C.acc, C.n_line)]; C["rna_flag"] = C.nTPM < 1.0
claimed = set(zip(C.n_line, C.acc))
def ref(acc, kind):
    lines = [l for l in X.index if (l, acc) not in claimed]
    if kind == "protein":
        col = X[acc]; q = np.quantile(col.dropna(), 0.10); v = col.loc[lines]; return float(np.mean(v.isna() | (v <= q)))
    raise ValueError
rows = []
for kind in ["protein", "rna"]:
    sens = float(np.sum(w * C[f"{kind}_flag"]) / w.sum())
    if kind == "protein": base = float(np.average([ref(a, "protein") for a in C.acc], weights=w))
    else:
        # RNA reference over the same claim mix (step 18 definition: other HPA lines, nTPM < 1)
        with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z: R = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
        R = R[R["Gene name"].isin(ACC)]; M = R.pivot_table(index="Cell line", columns="Gene name", values="nTPM", aggfunc="max")
        hc = set(zip(claims.cell_line.replace({"Jurkat": "JURKAT"}), claims.gene))
        base = float(np.average([float(np.mean(M.loc[[l for l in M.index if (l, g) not in hc], g].dropna() < 1)) for g in C.gene], weights=w))
    rows.append(dict(evidence=kind, sensitivity_on_compared_claims=sens, reference_flag_rate=base, LR_plus=sens / base if base > 0 else np.inf))
sens_or = float(np.sum(w * (C.protein_flag | C.rna_flag)) / w.sum()); sens_and = float(np.sum(w * (C.protein_flag & C.rna_flag)) / w.sum())
rows.append(dict(evidence="rna OR protein", sensitivity_on_compared_claims=sens_or, reference_flag_rate=np.nan, LR_plus=np.nan))
rows.append(dict(evidence="rna AND protein", sensitivity_on_compared_claims=sens_and, reference_flag_rate=np.nan, LR_plus=np.nan))
T = pd.DataFrame(rows); T.to_csv(out / "procan_vs_rna_sample_check.tsv", sep="\t", index=False)
C[["protein", "cell_line", "gene", "n_claims", "nTPM", "rna_flag", "protein_flag"]].to_csv(out / "claims_compared.tsv", sep="\t", index=False)
S["results"] = T.to_dict("records"); (out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
# alternative evidence file for the CLI/Explorer: per protein x line, 1 = quantified above the protein's 10th percentile, 0 = below/not quantified
det = X.notna() & (X.ge(X.quantile(0.10)))
det.astype(np.uint8).to_csv(out / "procan_detected_matrix.tsv.gz", sep="\t", compression="gzip")
# line map for the Explorer and the CLI: every HPA cell line (Cellosaurus accession from step 46) and every claim line -> ProCan row
H = pd.read_csv(RES / "46_cell_line_contamination/hpa_cell_lines_cellosaurus.tsv", sep="\t").fillna("")
LM = [dict(cell_line=r.cell_line, source="HPA", accession=r.accession, **dict(zip(["procan_row", "how"], procan_row(r.cell_line, r.accession or None)))) for r in H.itertuples()]
LM += [dict(cell_line=l, source="claims", accession=cellosaurus_acc(l) or "", **dict(zip(["procan_row", "how"], procan_row(l)))) for l in sorted(set(claims.cell_line))]
LM = pd.DataFrame(LM); LM.to_csv(out / "procan_line_map.tsv", sep="\t", index=False)
print("line map:", LM.groupby(["source", "how"]).size().to_string())
print(json.dumps({k: v for k, v in S.items() if k != "results"}, indent=0)); print(T.round(3).to_string())
print(C[["protein", "cell_line", "n_claims", "nTPM", "rna_flag", "protein_flag"]].to_string())
