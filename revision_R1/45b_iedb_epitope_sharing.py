"""Step 45b: experimentally mapped linear antibody epitopes (IEDB) shared between human proteins.

Data: Immune Epitope Database query API (https://query-api.iedb.org/bcell_search), human source proteins, linear peptides, positive B-cell assays
(54,353 assays; inputs/iedb/, downloaded 30 Nov 2026; IEDB terms of use: free, cite Vita et al.). For every distinct epitope sequence (6-30 residues) the
human reference proteome is searched for exact occurrences in proteins other than the epitope's source protein (and its gene). A protein that contains
an identical, experimentally recognised epitope is a candidate for cross-reactivity of antibodies against that epitope.
Outputs: results/45_immunogen_cross_reactivity/iedb_* (links, bin matrix, summary), used by step 45 for Figure S15.
"""
import sys, json, glob, gzip, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import load_atlas, REV, RES
OUT = RES / "45_immunogen_cross_reactivity"; OUT.mkdir(parents=True, exist_ok=True)
R = [r for f in sorted(glob.glob(str(REV / "inputs/iedb/bcell_human_linear_positive_*.json"))) for r in json.load(open(f))]
E = pd.DataFrame(R); E["seq"] = E.linear_sequence.fillna("").str.upper().str.replace(r"[^A-Z]", "", regex=True)
E["parent"] = E.parent_source_antigen_iri.fillna("").str.replace("UNIPROT:", "", regex=False).str.split("-").str[0]
E["wb"] = E.assay_names.fillna("").str.contains("western|immunoblot", case=False)
E = E[(E.seq.str.len() >= 6) & (E.seq.str.len() <= 30) & (E.parent != "")]
U = E.groupby(["seq", "parent"]).agg(n_assays=("bcell_id", "size"), wb=("wb", "max")).reset_index()
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
seqs = {}
with gzip.open(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz", "rt") as fh:
    acc = None
    for line in fh:
        if line.startswith(">"): acc = line.split("|")[1]; seqs[acc] = []
        else: seqs[acc].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
df = df[df.accession.isin(seqs)].reset_index(drop=True); mw = dict(zip(df.accession, df.mw_kda)); gene_of = dict(zip(df.accession, df.g))
K = 6
need = set(s[:K] for s in U.seq)
where = collections.defaultdict(set)
for a in df.accession:
    s = seqs[a]
    for i in range(len(s) - K + 1):
        w = s[i:i + K]
        if w in need: where[w].add(a)
links = []; shared = []
for r in U.itertuples():
    pg = gene_of.get(r.parent, "")
    hits = [a for a in where.get(r.seq[:K], ()) if a != r.parent and (not pg or gene_of.get(a) != pg) and r.seq in seqs[a]]
    shared.append(len(hits))
    for a in hits: links.append((r.seq, r.parent, pg, mw.get(r.parent, np.nan), a, gene_of.get(a, ""), mw[a], r.n_assays, bool(r.wb)))
U["n_other_proteins"] = shared; U["parent_in_atlas"] = U.parent.isin(mw)
L = pd.DataFrame(links, columns=["epitope", "source_accession", "source_gene", "source_mass_kda", "other_accession", "other_gene", "other_mass_kda", "n_assays", "western_blot_assay"])
U.to_csv(OUT / "iedb_epitopes.tsv.gz", sep="\t", index=False, compression="gzip"); L.to_csv(OUT / "iedb_epitope_links.tsv.gz", sep="\t", index=False, compression="gzip")
edges = np.array([5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 120, 150, 200, 300, 4000], float)
lab = [f"{int(a)}-{int(b)}" if b < 4000 else f">{int(a)}" for a, b in zip(edges[:-1], edges[1:])]
Ld = L.dropna(subset=["source_mass_kda"])
ia = np.clip(np.searchsorted(edges, Ld.source_mass_kda, side="right") - 1, 0, len(lab) - 1); ib = np.clip(np.searchsorted(edges, Ld.other_mass_kda, side="right") - 1, 0, len(lab) - 1)
Mx = np.zeros((len(lab), len(lab)), int)
for a_, b_ in zip(ia, ib): Mx[a_, b_] += 1
pd.DataFrame(Mx, index=lab, columns=lab).to_csv(OUT / "iedb_bin_links_matrix.tsv", sep="\t")
Ua = U[U.parent_in_atlas]
S = dict(source="IEDB query API bcell_search: human source, linear peptide, positive qualitative measure; downloaded 30 Nov 2026",
         n_assays=len(R), n_assays_6_30=len(E), n_distinct_epitope_protein_pairs=len(U), n_source_proteins=int(U.parent.nunique()), n_in_atlas=len(Ua),
         pct_epitopes_in_other_proteins=100 * float((Ua.n_other_proteins > 0).mean()), n_links=len(L),
         pct_links_same_size=100 * float((np.abs(Ld.other_mass_kda / Ld.source_mass_kda - 1) <= 0.10).mean()) if len(Ld) else np.nan,
         n_wb_epitopes=int(Ua.wb.sum()), pct_wb_epitopes_in_other_proteins=100 * float((Ua[Ua.wb].n_other_proteins > 0).mean()) if Ua.wb.any() else np.nan,
         top_shared=L.groupby(["source_gene"]).other_gene.nunique().sort_values(ascending=False).head(10).to_dict())
(OUT / "iedb_summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
pd.DataFrame([(k, json.dumps(v) if isinstance(v, (dict, list)) else v) for k, v in S.items()], columns=["quantity", "value"]).to_csv(OUT / "iedb_summary_flat.tsv", sep="\t", index=False)
