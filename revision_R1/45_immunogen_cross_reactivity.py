"""Step 45: potential antibody cross-reactivity from shared immunogen sequence, and the molecular-weight regions it connects.

Data: Human Protein Atlas v26 XML (inputs/hpa_xml/proteinatlas.xml.gz): every HPA antibody with its antigen (PrEST) sequence, target protein and western-blot
and protein-array validation; human reference proteome sequences (atlas accessions). Optional: IEDB linear B-cell epitopes on human proteins (step 45b).
Definition: an antibody's immunogen 'shares' a potential linear epitope with another human protein when both contain an identical 8-residue stretch
(linear B-cell epitopes are typically 5-15 residues); proteins encoded by the target gene are excluded. This is sequence potential, not demonstrated binding.
Outputs (results/45_immunogen_cross_reactivity/): per-antibody table, antibody-to-protein links, bin-to-bin link matrix and summary (the co-migration map, Figure 6, is drawn from these tables).
Tests: (i) share of antibodies with any shared stretch and with a sharing protein of similar mass (+/-10%); (ii) whether sharing is associated with HPA
western-blot and protein-array validation outcomes (Fisher's exact test).
"""
import sys, json, gzip, re, collections; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
import xml.etree.ElementTree as ET
from scipy.stats import fisher_exact
from common import load_atlas, REV, RES
OUT = RES / "45_immunogen_cross_reactivity"; OUT.mkdir(parents=True, exist_ok=True)
K = 8
# antibodies, antigens and validation, streamed from the XML
cache = OUT / "hpa_antibodies.tsv"
if not cache.exists():
    rows = []
    with gzip.open(REV / "inputs/hpa_xml/proteinatlas.xml.gz", "rb") as fh:
        for ev, el in ET.iterparse(fh, events=("end",)):
            if el.tag != "entry": continue
            gene = (el.findtext("name") or "").strip()
            ups = [x.attrib.get("id") for x in el.iter("xref") if x.attrib.get("db") == "Uniprot/SWISSPROT"]
            for a in el.findall("antibody"):
                ag = (a.findtext("antigenSequence") or "").strip()
                if not ag: continue
                def ver(tag):
                    n = a.find(tag)
                    if n is None: return ""
                    v = [x.text for x in n.findall("verification") if x.attrib.get("type") == "validation"]
                    return (v[0] or "") if v else ""
                rows.append(dict(antibody=a.attrib.get("id"), gene=gene, uniprot=";".join(ups), clonality=a.attrib.get("clonality", ""), antigen=ag,
                                 wb=ver("westernBlot"), protein_array=ver("proteinArray")))
            el.clear()
    pd.DataFrame(rows).to_csv(cache, sep="\t", index=False)
AB = pd.read_csv(cache, sep="\t", dtype=str).fillna("")
# proteome sequences and masses (atlas)
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
seqs = {}
with gzip.open(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz", "rt") as fh:
    acc = None
    for line in fh:
        if line.startswith(">"): acc = line.split("|")[1]; seqs[acc] = []
        else: seqs[acc].append(line.strip())
seqs = {k: "".join(v) for k, v in seqs.items()}
fx = REV / "inputs/esm_missing_sequences/atlas_release_sequences_missing_from_current.fasta"
if fx.exists():
    acc = None
    for line in open(fx):
        if line.startswith(">"): acc = line.split("|")[1] if "|" in line else line[1:].split()[0]; seqs[acc] = ""
        elif acc: seqs[acc] += line.strip()
df = df[df.accession.isin(seqs)].reset_index(drop=True)
mw = dict(zip(df.accession, df.mw_kda)); gene_of = dict(zip(df.accession, df.g)); acc_of_gene = collections.defaultdict(set)
for a, g in zip(df.accession, df.g): acc_of_gene[g].add(a)
# k-mer matching (only k-mers that occur in antigens are indexed)
AB = AB[AB.antigen.str.len() >= K].copy()
need = set()
for s in AB.antigen: need.update(s[i:i + K] for i in range(len(s) - K + 1))
where = collections.defaultdict(set)
for a in df.accession:
    s = seqs[a]
    for i in range(len(s) - K + 1):
        w = s[i:i + K]
        if w in need: where[w].add(a)
links = []; per_ab = []
for r in AB.itertuples():
    tg = r.gene.upper(); targets = set(r.uniprot.split(";")) | acc_of_gene.get(tg, set())
    tmass = [mw[t] for t in targets if t in mw]; tm = float(np.median(tmass)) if tmass else np.nan
    hits = collections.Counter()
    for i in range(len(r.antigen) - K + 1):
        for a in where.get(r.antigen[i:i + K], ()):
            if a not in targets and gene_of.get(a) != tg: hits[a] += 1
    same = [a for a in hits if tm == tm and abs(mw[a] / tm - 1) <= 0.10]
    per_ab.append(dict(antibody=r.antibody, gene=r.gene, target_mass_kda=tm, n_offtarget_proteins=len(hits), n_offtarget_same_size=len(same),
                       max_shared_kmers=max(hits.values()) if hits else 0, offtargets=";".join(f"{gene_of.get(a, a)}({hits[a]})" for a, _ in hits.most_common(8)),
                       wb=r.wb, protein_array=r.protein_array))
    for a, n in hits.items(): links.append((r.antibody, r.gene, tm, a, gene_of.get(a, ""), mw[a], n))
PA = pd.DataFrame(per_ab); PA.to_csv(OUT / "antibodies_shared_immunogen.tsv", sep="\t", index=False)
L = pd.DataFrame(links, columns=["antibody", "target_gene", "target_mass_kda", "offtarget_accession", "offtarget_gene", "offtarget_mass_kda", "shared_8mers"])
L.to_csv(OUT / "antibody_offtarget_links.tsv.gz", sep="\t", index=False, compression="gzip")
# molecular-weight bins connected by shared immunogen sequence (bins widen with mass)
edges = np.array([5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 100, 120, 150, 200, 300, 4000], float)
lab = [f"{int(a)}-{int(b)}" if b < 4000 else f">{int(a)}" for a, b in zip(edges[:-1], edges[1:])]
Ld = L.dropna(subset=["target_mass_kda"]); Ld = Ld[(Ld.target_mass_kda >= 5) & (Ld.offtarget_mass_kda >= 5)]
ia = np.clip(np.searchsorted(edges, Ld.target_mass_kda, side="right") - 1, 0, len(lab) - 1); ib = np.clip(np.searchsorted(edges, Ld.offtarget_mass_kda, side="right") - 1, 0, len(lab) - 1)
Mx = np.zeros((len(lab), len(lab)), int)
for a_, b_ in zip(ia, ib): Mx[a_, b_] += 1
pd.DataFrame(Mx, index=lab, columns=lab).to_csv(OUT / "bin_links_matrix.tsv", sep="\t")
# association with validation outcomes
def assoc(col, good, bad):
    d = PA[PA[col].isin(good + bad)]; x = d.n_offtarget_proteins > 0; ok = d[col].isin(good)
    t = [[int((x & ok).sum()), int((x & ~ok).sum())], [int((~x & ok).sum()), int((~x & ~ok).sum())]]
    orr, p = fisher_exact(t) if min(map(min, t)) >= 0 and len(d) else (np.nan, np.nan)
    return dict(n=len(d), share_good_with_sharing=float(ok[x].mean()) if x.any() else np.nan, share_good_without_sharing=float(ok[~x].mean()) if (~x).any() else np.nan,
                odds_ratio_good_if_sharing=float(orr), P=float(p), table=t)
def split_wb():
    """WB verification rate per exclusive sharing class: none, only proteins of similar mass (+-10%), only proteins of different mass, or both."""
    d = PA[PA.wb.isin(["supported", "enhanced", "uncertain"])].copy(); d["good"] = d.wb.isin(["supported", "enhanced"])
    d["cls"] = np.where(d.n_offtarget_proteins == 0, "none", np.where(d.n_offtarget_same_size == d.n_offtarget_proteins, "only similar mass",
                        np.where(d.n_offtarget_same_size == 0, "only different mass", "both")))
    return {c: dict(n=int(len(g)), pct_verified=100 * float(g.good.mean())) for c, g in d.groupby("cls")}
S = dict(source="Human Protein Atlas v26 XML (antigen sequences, WB and protein-array validation); human reference proteome; k = 8",
         n_antibodies_with_antigen=len(PA), n_genes=int(PA.gene.nunique()), median_antigen_length=float(AB.antigen.str.len().median()),
         pct_with_any_offtarget=100 * float((PA.n_offtarget_proteins > 0).mean()), pct_with_same_size_offtarget=100 * float((PA.n_offtarget_same_size > 0).mean()),
         n_links=len(L), pct_links_same_size=100 * float((np.abs(Ld.offtarget_mass_kda / Ld.target_mass_kda - 1) <= 0.10).mean()) if len(Ld) else np.nan,
         wb_values=PA.wb.value_counts().to_dict(), protein_array_values=PA.protein_array.value_counts().to_dict(),
         wb_assoc=assoc("wb", ["supported", "enhanced"], ["uncertain", "not supported"]), wb_split=split_wb(), pa_assoc=assoc("protein_array", ["supported"], ["uncertain", "not supported"]))
(OUT / "summary.json").write_text(json.dumps(S, indent=1, default=str)); print(json.dumps(S, indent=1, default=str))
def _flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, p + str(k) + ".")
        else: yield (p + str(k), v if not isinstance(v, list) else json.dumps(v))
pd.DataFrame(list(_flat(S)), columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)
