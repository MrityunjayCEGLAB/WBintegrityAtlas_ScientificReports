"""Step 46: cell-line misidentification and contamination, kept apart from documented malpractice.

A claim of a protein in a cell line that cannot express it can arise from antibody non-specificity, error, relabelling - or from the cells not being what
they are called (misidentified or cross-contaminated lines). Cellosaurus (Bairoch 2018) records problematic cell lines ('CC   Problematic cell line:
Misidentified/Contaminated ...'), including the ICLAC register. Here we
  (1) flags the 1,206 Human Protein Atlas cell lines and the cell lines of the 230 'impossible protein' claims that are registered as problematic;
  (2) checks whether any documented relabelling case (ORI findings and journal notices) concerns cell-line identity rather than relabelled blots;
  (3) writes a lookup used by the Explorer and wb_check_claim.py to warn when the claimed line is registered as problematic.
Data: inputs/cellosaurus/cellosaurus.txt (ftp.expasy.org, downloaded 30 Nov 2026; CC BY 4.0).
Outputs: results/46_cell_line_contamination/
"""
import sys, json, re, zipfile, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import pandas as pd
from common import REV, RES
OUT = RES / "46_cell_line_contamination"; OUT.mkdir(parents=True, exist_ok=True)
def key(x): return re.sub(r"[^A-Z0-9]", "", str(x).upper())
# Cellosaurus records of human lines
recs, cur = [], None
for line in open(REV / "inputs/cellosaurus/cellosaurus.txt", encoding="utf-8", errors="replace"):
    t, v = line[:2], line[5:].rstrip("\n")
    if t == "ID": cur = dict(id=v, ac="", sy=[], ox="", problem=[], cat="")
    elif cur is None: continue
    elif t == "AC": cur["ac"] = v
    elif t == "SY": cur["sy"] += [s.strip() for s in v.split(";") if s.strip()]
    elif t == "OX": cur["ox"] += v
    elif t == "CA": cur["cat"] = v
    elif t == "CC" and v.startswith("Problematic cell line:"): cur["problem"].append(v[len("Problematic cell line:"):].strip())
    elif t == "//":
        if "NCBI_TaxID=9606" in cur["ox"]: recs.append(cur)
        cur = None
C = pd.DataFrame(recs); C["problematic"] = C.problem.map(bool)
def category(notes):
    """Cellosaurus problem type from the first words of the note: identity problem (misidentified/contaminated), misclassification (tumour type) or retraction."""
    t = " ".join(notes).strip().lower()
    if not t: return ""
    if re.match(r"(partially |possibly |probably )?(contaminated|misidentified)", t): return "misidentified/contaminated"
    if re.match(r"(may be |possibly |probably )?misclassified", t): return "misclassified"
    if t.startswith("retracted"): return "retracted"
    return "other"
C["category"] = C.problem.map(category)
ids, syns = collections.defaultdict(list), collections.defaultdict(list)
for r in C.itertuples():
    ids[key(r.id)].append(r.Index)
    for n in r.sy: syns[key(n)].append(r.Index)
def lookup(name):
    """Exact primary-name match first; a synonym only if it is unambiguous (one record) and no record has it as primary name."""
    k = key(name); ix = ids.get(k, [])
    if not ix:
        ix = syns.get(k, [])
        if len(ix) != 1: return None
    r = C.loc[ix[0]] if len(ix) == 1 else C.loc[ix].sort_values("problematic").iloc[0]   # several records with the same primary name: prefer the non-problematic one
    return dict(cellosaurus_id=r.id, accession=r.ac, problematic=bool(r.problematic), category=r.category, note=" | ".join(r.problem))
# HPA cell lines and claim lines
with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z:
    hl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Cell line"]).drop_duplicates()["Cell line"].tolist()
H = pd.DataFrame([dict(cell_line=l, **(lookup(l) or dict(cellosaurus_id="", accession="", problematic=False, category="", note="not matched"))) for l in hl])
H.to_csv(OUT / "hpa_cell_lines_cellosaurus.tsv", sep="\t", index=False)
claims = pd.read_excel(REV / "inputs/impossible_proteins/supplementary_file_1.xlsx")
CL = pd.DataFrame([dict(cell_line=l, **(lookup(l) or dict(cellosaurus_id="", accession="", problematic=False, category="", note="not matched"))) for l in sorted(claims.cell_line.unique())])
CL["n_claims"] = CL.cell_line.map(claims.cell_line.value_counts())
CL.to_csv(OUT / "claim_cell_lines_cellosaurus.tsv", sep="\t", index=False)
# documented relabelling cases that mention cell-line identity
P = pd.read_csv(REV / "inputs/public_cases/curated_pairs.tsv", sep="\t", dtype=str).fillna("")
pat = re.compile(r"contaminat|misidentif|cell line (?:authentication|identity)|STR profil|cross-contaminat", re.I)
P["mentions_cell_line_identity"] = P.quote.str.contains(pat) | P.curator_note.str.contains(pat)
cases = pd.read_csv(REV / "inputs/public_cases/cases_public_documented.tsv", sep="\t", dtype=str).fillna("")
txtcols = [c for c in cases.columns if cases[c].str.len().mean() > 20]
cases["mentions_cell_line_identity"] = cases[txtcols].apply(lambda r: bool(pat.search(" ".join(r))), axis=1)
# lookup for the tools: every registered problematic human line, by normalised name
LK = {}
for r in C[C.problematic].itertuples():
    for n in [r.id] + r.sy:
        k = key(n); hit = lookup(n)
        if hit and hit["problematic"] and hit["accession"] == r.ac: LK[k] = dict(name=r.id, accession=r.ac, category=r.category, note=" | ".join(r.problem)[:400])   # only names that resolve to this record
(OUT / "problematic_cell_lines_lookup.json").write_text(json.dumps(LK, separators=(",", ":"), ensure_ascii=False))
S = dict(source="Cellosaurus (cellosaurus.txt, downloaded 30 Nov 2026), human cell lines; 'Problematic cell line' comments (misidentified/contaminated)",
         n_human_lines=len(C), n_human_problematic=int(C.problematic.sum()),
         n_human_by_category=C[C.problematic].category.value_counts().to_dict(),
         n_hpa_lines=len(H), n_hpa_matched=int((H.note != "not matched").sum()), n_hpa_problematic=int(H.problematic.sum()),
         n_hpa_by_category=H[H.problematic].category.value_counts().to_dict(),
         n_hpa_misidentified_contaminated=int((H.category == "misidentified/contaminated").sum()), n_hpa_misclassified=int((H.category == "misclassified").sum()),
         hpa_problematic_lines=H[H.problematic].cell_line.tolist(),
         n_claim_lines=len(CL), claim_lines_problematic=CL[CL.problematic].cell_line.tolist(), n_claims_in_problematic_lines=int(CL[CL.problematic].n_claims.sum()),
         n_documented_pairs=len(P), n_pairs_mentioning_cell_line_identity=int(P.mentions_cell_line_identity.sum()),
         n_documented_cases=len(cases), n_cases_mentioning_cell_line_identity=int(cases.mentions_cell_line_identity.sum()),
         cases_mentioning=cases[cases.mentions_cell_line_identity].iloc[:, 0].tolist())
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
pd.DataFrame([(k, json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in S.items()], columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)
