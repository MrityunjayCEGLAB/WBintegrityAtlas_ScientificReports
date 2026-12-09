"""Step 54a: proteolytic-fragment, proteoform, domain and tissue-proteome resources, and what they add to the atlas.

Fetch (python3 code/54a_limitation_resources.py fetch; downloads are cached and existing files reused):
  MEROPS   Substrate_search.txt (EBI FTP, current_release, 28 MB)                         -> inputs/merops/raw/
  TopFIND  TopFIND_20211220.sql.gz (complete SQL dump, 232 MB; CC BY, modified redistribution needs permission) -> inputs/topfind/raw/
  HPfA     Human Proteoform Atlas public API (http://api.human-proteoform-atlas.org, /api/Proteoforms, 67 pages of 1,000) -> inputs/hpfa/raw/
  PROTOMAP Dix et al. 2008 Cell supplementary PDFs (Elsevier CDN, mmc1-6; tables are PDF only) -> inputs/protomap/raw/
  Tissue proteomes: Wang et al. 2019 (PXD010154, 29 tissues) and Jiang et al. 2020 (PXD016999, GTEx, 17 tissues) as re-processed by PaxDb v6.1 (step 53a)
  InterPro: InterPro/Pfam cross-references and Domain features from UniProt REST (step 53a, human_features.tsv.gz)
Analyse (python3 code/54a_limitation_resources.py analyse) -> results/54_limitation_resources/:
  A. cleavage_fragments_human.tsv.gz - per atlas protein, the masses of known cleavage fragments: MEROPS physiological cleavages (P1 residue checked against the
     current sequence), TopFIND cleavages and internal N-/C-termini (TopFIND evidence includes MEROPS, UniProt and N-terminomics), PROTOMAP apoptotic
     cleavage list (gene level flag only; the tables give no fragment masses), UniProt mature chains/peptides/propeptides (processing products).
     Validation: PUMBA reproducible lower bands (step 42; secondary peaks in >= 2 runs, lighter than the main band) are tested against the fragment
     masses (scaled to the measured main band: expected = main x fragment/full-length; match = within 10%), with a permutation null (fragment fractions
     shuffled among proteins, 1,000 permutations).
  B. HPfA proteoforms: per protein, the number of proteoforms and truncated proteoforms and their masses (sequence + modification mass deltas); same
     band-matching test.
  C. interpro_migration_features.tsv - InterPro-derived features (counts of InterPro entries, Pfam families, UniProt Domain features, domain coverage,
     and 0/1 indicators of the 100 most frequent InterPro entries among the measured proteins) added to the migration models with the same target,
     proteins, folds and models as step 43 (gradient boosting 17 features; ensemble GBM + MLP on ESM-2 + 17 features, 3 MLP seeds); primary metric
     share within 10%, paired bootstrap 95% CI (2,000) of the difference.
  D. tissue_protein_vs_rna.tsv - protein-level detection per tissue (Wang 2019 and Jiang 2020 via PaxDb) next to HPA RNA consensus (nTPM >= 1), for
     matching tissues: proteins detected, share of RNA-detected proteins also protein-detected, and how many same-mass (+-5%) candidates remain."""
import sys, json, re, gzip, time, math, urllib.request
from pathlib import Path
HERE = Path(__file__).parent; sys.path.insert(0, str(HERE)); from common import REV
UA = {"User-Agent": "WB-IntegrityAtlas research script (academic)"}
MODE = sys.argv[1] if len(sys.argv) > 1 else "analyse"


def get(url, path, timeout=900):
    path = Path(path)
    if path.exists() and path.stat().st_size > 0: return path
    path.parent.mkdir(parents=True, exist_ok=True); tmp = path.with_suffix(path.suffix + ".part")
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r, open(tmp, "wb") as fh:
                while True:
                    b = r.read(1 << 20)
                    if not b: break
                    fh.write(b)
            tmp.rename(path); return path
        except Exception as e:
            print("retry", url[:100], e, file=sys.stderr); time.sleep(10 * (attempt + 1))
    raise RuntimeError(url)


if MODE == "fetch":
    get("https://ftp.ebi.ac.uk/pub/databases/merops/current_release/Substrate_search.txt", REV / "inputs/merops/raw/Substrate_search.txt")
    get("https://topfind.clip.msl.ubc.ca/assets/TopFIND_20211220.sql.gz", REV / "inputs/topfind/raw/TopFIND_20211220.sql.gz")
    for i in range(1, 7):
        get(f"https://ars.els-cdn.com/content/image/1-s2.0-S0092867408008258-mmc{i}.pdf", REV / f"inputs/protomap/raw/cell2008_mmc{i}.pdf")
    hp = REV / "inputs/hpfa/raw"; hp.mkdir(parents=True, exist_ok=True)
    first = json.loads(get("http://api.human-proteoform-atlas.org/api/Proteoforms?pageSize=1000&page=1", hp / "proteoforms_p1.json").read_text())
    for p in range(2, math.ceil(first["count"] / 1000) + 1):
        get(f"http://api.human-proteoform-atlas.org/api/Proteoforms?pageSize=1000&page={p}", hp / f"proteoforms_p{p}.json"); time.sleep(1)
    print("fetch done"); sys.exit()

# analysis
src24 = open(HERE / "24_migration_classes_relative_tolerance.py").read(); g24 = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(src24[: src24.index('pred = {"ridge"')], g24)
X, y, groups, P, np, pd, RES, seqs = g24["X"], g24["y"], g24["groups"], g24["P"], g24["np"], g24["pd"], g24["RES"], g24["seqs"]
df = g24["df"]
sys.path.insert(0, str(HERE))
out = RES / "54_limitation_resources"; out.mkdir(parents=True, exist_ok=True)
fx = REV / "inputs/esm_missing_sequences/atlas_release_sequences_missing_from_current.fasta"
if fx.exists():
    cur = None
    for line in open(fx):
        if line.startswith(">"): cur = line.split("|")[1] if "|" in line else line[1:].split()[0]; seqs[cur] = ""
        elif cur: seqs[cur] += line.strip()
S = {}; rng = np.random.default_rng(54)
ATL = set(df.acc)
AVG = dict(A=71.0788, R=156.1875, N=114.1038, D=115.0886, C=103.1388, E=129.1155, Q=128.1307, G=57.0519, H=137.1411, I=113.1594, L=113.1594, K=128.1741,
           M=131.1926, F=147.1766, P=97.1167, S=87.0782, T=101.1051, W=186.2132, Y=163.1760, V=99.1326, U=150.0388, O=237.3018)
def mass(s): return (sum(AVG.get(c, 110.0) for c in s) + 18.015) / 1000      # kDa, average isotopic
THREE = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Glu="E", Gln="Q", Gly="G", His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S", Thr="T",
             Trp="W", Tyr="Y", Val="V")
frag = []                                   # (accession, source, kind, start, end) 1-based inclusive


def add_cut(acc, src, p1):                  # cleavage after residue p1 -> two fragments
    s = seqs.get(acc, "")
    if 1 <= p1 < len(s): frag.append((acc, src, "N-fragment", 1, p1)); frag.append((acc, src, "C-fragment", p1 + 1, len(s)))


# ---- MEROPS
_rows = []
for line in open(REV / "inputs/merops/raw/Substrate_search.txt", encoding="latin-1"):      # MySQL tab dump, values quoted with ' ; split on tabs so that apostrophes inside values are kept
    f = [x.strip() for x in line.rstrip("\n").split("\t")]
    f = [x[1:-1] if len(x) >= 2 and x[0] == "'" and x[-1] == "'" else x for x in f]
    if len(f) >= 23: _rows.append(f[:23])
M = pd.DataFrame(_rows).replace("NULL", np.nan)
M = M.rename(columns={0: "cle", 1: "merops_id", 2: "substrate", 3: "cleavage", 7: "P1", 13: "uniprot", 14: "p1_pos", 15: "organism", 16: "protease", 22: "type"})
m_h = M[M.uniprot.isin(ATL)].copy(); m_h["p1_pos"] = pd.to_numeric(m_h.p1_pos, errors="coerce")
m_h["ok"] = [isinstance(r, str) and pd.notna(p) and 1 <= p <= len(seqs.get(a, "")) and seqs[a][int(p) - 1] == THREE.get(r, "?") for a, r, p in zip(m_h.uniprot, m_h.P1, m_h.p1_pos)]
S["merops"] = dict(rows_total=len(M), rows_human_atlas=len(m_h), rows_p1_matches_current_sequence=int(m_h.ok.sum()), types=m_h.type.value_counts().to_dict(),
                   proteins_any=int(m_h.uniprot.nunique()), proteins_physiological=int(m_h[m_h.ok & (m_h.type == "physiological")].uniprot.nunique()))
for a, p in m_h[m_h.ok & (m_h.type == "physiological")][["uniprot", "p1_pos"]].drop_duplicates().itertuples(index=False): add_cut(a, "MEROPS physiological", int(p))


# ---- TopFIND (parse the INSERT statements of the needed tables)
def sql_rows(path, tables):
    rx = re.compile(r"^INSERT INTO `(\w+)` VALUES ")
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = rx.match(line)
            if not m or m.group(1) not in tables: continue
            t = m.group(1); s = line[m.end():]; i, n = 0, len(s)
            while i < n:
                if s[i] != "(": i += 1; continue
                i += 1; row, cur, q = [], [], False
                while i < n:
                    c = s[i]
                    if q:
                        if c == "\\": cur.append(s[i + 1]); i += 2; continue
                        if c == "'": q = False
                        else: cur.append(c)
                    elif c == "'": q = True
                    elif c == ",": row.append("".join(cur)); cur = []
                    elif c == ")": row.append("".join(cur)); i += 1; break
                    else: cur.append(c)
                    i += 1
                yield t, row


tf = {"proteins": {}, "cleavages": [], "nterms": [], "cterms": []}
for t, r in sql_rows(REV / "inputs/topfind/raw/TopFIND_20211220.sql.gz", {"proteins", "cleavages", "nterms", "cterms"}):
    if t == "proteins": tf["proteins"][r[0]] = r[1]
    elif t == "cleavages": tf["cleavages"].append((r[1], r[2], r[4]))
    else: tf[t].append((r[1], r[2]))
pid2ac = tf["proteins"]
cl = pd.DataFrame(tf["cleavages"], columns=["protease_id", "substrate_id", "pos"]); cl["ac"] = cl.substrate_id.map(pid2ac); cl["pos"] = pd.to_numeric(cl.pos, errors="coerce")
nt = pd.DataFrame(tf["nterms"], columns=["pid", "pos"]); nt["ac"] = nt.pid.map(pid2ac); nt["pos"] = pd.to_numeric(nt.pos, errors="coerce")
ct = pd.DataFrame(tf["cterms"], columns=["pid", "pos"]); ct["ac"] = ct.pid.map(pid2ac); ct["pos"] = pd.to_numeric(ct.pos, errors="coerce")
S["topfind"] = dict(proteins_in_dump=len(pid2ac), cleavages=len(cl), nterms=len(nt), cterms=len(ct), cleavage_substrates_in_atlas=int(cl.ac.isin(ATL).sum()),
                    nterms_in_atlas=int(nt.ac.isin(ATL).sum()), cterms_in_atlas=int(ct.ac.isin(ATL).sum()))
for a, p in cl[cl.ac.isin(ATL)][["ac", "pos"]].dropna().drop_duplicates().itertuples(index=False): add_cut(a, "TopFIND cleavage", int(p))
for a, p in nt[nt.ac.isin(ATL)][["ac", "pos"]].dropna().drop_duplicates().itertuples(index=False):   # internal N-terminus at residue p (p > 2: not Met removal)
    s = seqs.get(a, "")
    if 2 < p <= len(s): frag.append((a, "TopFIND N-terminus", "C-fragment", int(p), len(s)))
for a, p in ct[ct.ac.isin(ATL)][["ac", "pos"]].dropna().drop_duplicates().itertuples(index=False):
    s = seqs.get(a, "")
    if 1 <= p < len(s) - 1: frag.append((a, "TopFIND C-terminus", "N-fragment", 1, int(p)))

# ---- UniProt processing products (chains, peptides, propeptides) from the current release (step 53a download)
UH = pd.read_csv(REV / "inputs/uniprot_other_species/raw/human_features.tsv.gz", sep="\t", dtype=str).fillna("")
UH = UH[UH.Entry.isin(ATL)].set_index("Entry")
for a, row in UH.iterrows():
    n = len(seqs.get(a, ""))
    for col, kind in [("Chain", "UniProt chain"), ("Peptide", "UniProt peptide"), ("Propeptide", "UniProt propeptide")]:
        for m in re.finditer(r"(?:CHAIN|PEPTIDE|PROPEP)\s+(\d+)\.\.(\d+)", row[col]):
            s0, e0 = int(m.group(1)), int(m.group(2))
            if n and (s0 > 2 or e0 < n) and e0 <= n: frag.append((a, kind, "processed", s0, e0))

# ---- PROTOMAP (gene-level: proteins reported cleaved in apoptosis; Table S1 text)
import subprocess
txt = subprocess.run(["pdftotext", "-layout", str(REV / "inputs/protomap/raw/cell2008_mmc2.pdf"), "-"], capture_output=True, text=True).stdout
pm_genes = set(re.findall(r"^\s*([A-Z0-9][A-Z0-9\-]{1,14})\s+\S", txt, re.M)) & set(df.g)
pm_ipi = set(re.findall(r"IPI\d{8}", txt))
S["protomap"] = dict(ipi_numbers_in_table_s1=len(pm_ipi), atlas_genes_matched=len(pm_genes))

F = pd.DataFrame(frag, columns=["accession", "source", "kind", "start", "end"]).drop_duplicates()
F["frag_kda"] = [mass(seqs[a][s - 1:e]) for a, s, e in zip(F.accession, F.start, F.end)]
F["full_kda"] = [mass(seqs[a]) for a in F.accession]; F["fraction"] = F.frag_kda / F.full_kda
F["usable"] = (F.frag_kda >= 10) & (F.fraction <= 0.9)      # a separate band: >= 10 kDa and >= 10% lighter than the full-length protein
F.to_csv(out / "cleavage_fragments_human.tsv.gz", sep="\t", index=False)
cov = F[F.usable].groupby("source").accession.nunique().to_dict()
S["fragments"] = dict(proteins_with_usable_fragment_by_source=cov, proteins_with_usable_fragment_any=int(F[F.usable].accession.nunique()),
                      proteins_with_usable_fragment_cleavage_only=int(F[F.usable & F.source.str.match("MEROPS|TopFIND")].accession.nunique()),
                      n_atlas=len(df), protomap_flag_proteins=len(pm_genes))
print(json.dumps(S, indent=1, default=str), flush=True)


# ---- HPfA proteoforms
def hpfa():
    rows = []
    for f in sorted((REV / "inputs/hpfa/raw").glob("proteoforms_p*.json")):
        for it in json.loads(f.read_text())["items"]:
            for pr in it.get("proteins") or []:
                a = (pr.get("protein") or {}).get("accession", "")
                rows.append(dict(record=it["biologicalRecordNumber"], accession=a, start=pr.get("proteinStart"), stop=pr.get("proteinStop"), sequence=it.get("sequence", ""),
                                 mod_delta=sum(float(m.get("monoisotopicMassDelta") or 0) for m in it.get("modifications") or [])))
    return pd.DataFrame(rows)


H = hpfa(); H["base_acc"] = H.accession.str.split("-").str[0]
H = H[H.base_acc.isin(ATL)].copy()
H["pf_kda"] = [mass(s) + d / 1000 for s, d in zip(H.sequence, H.mod_delta)]; H["full_kda"] = H.base_acc.map(lambda a: mass(seqs[a]))
H["fraction"] = H.pf_kda / H.full_kda
H["truncated"] = (H.start > 2) | (H.stop < H.base_acc.map(lambda a: len(seqs[a])))
S["hpfa"] = dict(proteoforms_total=sum(json.loads(f.read_text())["count"] for f in [REV / "inputs/hpfa/raw/proteoforms_p1.json"]), proteoform_rows_atlas=len(H),
                 atlas_proteins=int(H.base_acc.nunique()), atlas_proteins_with_truncated=int(H[H.truncated].base_acc.nunique()),
                 median_proteoform_kda=float(H.pf_kda.median()), pct_proteoforms_le30kda=100 * float((H.pf_kda <= 30).mean()),
                 atlas_proteins_with_usable_truncation=int(H[H.truncated & (H.pf_kda >= 10) & (H.fraction <= 0.9)].base_acc.nunique()),
                 pumba_proteins_covered=int(H.base_acc.isin(set(P.acc)).sum() and H[H.base_acc.isin(set(P.acc))].base_acc.nunique()))
H.drop(columns=["sequence"]).to_csv(out / "hpfa_proteoforms_atlas.tsv.gz", sep="\t", index=False)
F2 = pd.concat([F[["accession", "source", "fraction", "frag_kda", "usable"]],
                H.assign(accession=H.base_acc, source="HPfA truncated proteoform", frag_kda=H.pf_kda, usable=H.truncated & (H.pf_kda >= 10) & (H.fraction <= 0.9))[
                    ["accession", "source", "fraction", "frag_kda", "usable"]]])

# ---- validation against PUMBA reproducible lower bands (step 42)
B = pd.read_csv(RES / "42_pumba_bands/protein_bands_per_cell_line.tsv", sep="\t")
low = []
for a, main, eb in zip(B.accession, B.main_kda, B.extra_bands.fillna("")):
    for x in str(eb).split(";"):
        m = re.match(r"([\d.]+)\((\d+)\)", x)
        if m and float(m.group(1)) < main * 0.9: low.append((a, main, float(m.group(1))))
LB = pd.DataFrame(low, columns=["accession", "main_kda", "band_kda"])
S["pumba_lower_bands"] = dict(n_bands=len(LB), n_proteins=int(LB.accession.nunique()), n_measured=len(B))
val = []
for src_lab, sel in [("any cleavage source (MEROPS/TopFIND)", F2.source.str.match("MEROPS|TopFIND")), ("UniProt processing", F2.source.str.startswith("UniProt")),
                     ("HPfA truncated proteoform", F2.source.str.startswith("HPfA")), ("all sources", np.ones(len(F2), bool))]:
    G = F2[sel & F2.usable]; fr = G.groupby("accession").fraction.apply(lambda v: np.unique(np.round(v.to_numpy(), 4))).to_dict()
    cand = [a for a in LB.accession.unique() if a in fr]
    def n_match(assign):
        k = 0
        for a in cand:
            fl = assign[a]; bb = LB[LB.accession == a]
            k += int(any(np.any(np.abs(b / (mn * fl) - 1) <= 0.10) for mn, b in zip(bb.main_kda, bb.band_kda)))
        return k
    obs_k = n_match(fr) if cand else 0
    pool = [fr[a] for a in fr if a in set(B.accession)]; null = []
    for _ in range(1000 if cand else 0):
        null.append(n_match({a: pool[rng.integers(len(pool))] for a in cand}))
    # how often do proteins with a known fragment have a reproducible lower band at all (vs measured proteins without one)?
    has = B.accession.isin(fr); lb = B.accession.isin(set(LB.accession))
    val.append(dict(source=src_lab, measured_proteins_with_fragment=int(has.sum()), pct_with_lower_band_if_fragment=100 * float(lb[has].mean()) if has.any() else np.nan,
                    pct_with_lower_band_if_no_fragment=100 * float(lb[~has].mean()), lower_band_proteins_with_fragment=len(cand), matched=obs_k,
                    pct_matched=100 * obs_k / len(cand) if cand else np.nan, null_mean_matched=float(np.mean(null)) if null else np.nan,
                    perm_p=float((np.sum(np.array(null) >= obs_k) + 1) / (len(null) + 1)) if null else np.nan))
V = pd.DataFrame(val); V.to_csv(out / "fragment_band_validation.tsv", sep="\t", index=False); S["fragment_band_validation"] = V.to_dict("records")
print(V.to_string(), flush=True)
# per-protein summary for the Explorer (fragment masses as kDa list, by source)
summ = F2[F2.usable].groupby("accession").apply(lambda g: pd.Series(dict(n_fragments=len(g), sources=";".join(sorted(set(g.source))),
                                                                        fragment_kda=";".join(f"{v:.1f}" for v in sorted(set(np.round(g.frag_kda, 1))))))).reset_index()
summ["protomap_apoptotic_cleavage"] = summ.accession.map(dict(zip(df.acc, df.g))).isin(pm_genes)
pm_only = df[df.g.isin(pm_genes) & ~df.acc.isin(summ.accession)][["acc"]].rename(columns={"acc": "accession"}).assign(n_fragments=0, sources="", fragment_kda="", protomap_apoptotic_cleavage=True)
pd.concat([summ, pm_only]).to_csv(out / "protein_known_fragments.tsv", sep="\t", index=False)

# ---- C. InterPro-derived migration features (same CV as step 43)
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.model_selection import GroupKFold
from joblib import Parallel, delayed
U = UH.reindex(P.acc).fillna("")
def ft_cov(field, n, tag="DOMAIN"):
    if not field or not n: return 0.0
    c = np.zeros(n, bool)
    for m in re.finditer(tag + r"\s+(\d+)\.\.(\d+)", field): c[int(m.group(1)) - 1:min(int(m.group(2)), n)] = True
    return float(c.mean())
ipr = U.InterPro.str.findall(r"IPR\d+"); pf = U.Pfam.str.findall(r"PF\d+")
lens = np.array([len(seqs.get(a, "")) for a in P.acc])
XI = pd.DataFrame(dict(n_interpro=np.log1p(ipr.str.len().to_numpy()), n_pfam=np.log1p(pf.str.len().to_numpy()),
                       n_domain_ft=np.log1p(U["Domain [FT]"].str.count("DOMAIN").to_numpy()), domain_cov=[ft_cov(f, n) for f, n in zip(U["Domain [FT]"], lens)],
                       no_interpro=(ipr.str.len() == 0).astype(float).to_numpy()))
from collections import Counter
top = [k for k, _ in Counter(x for l in ipr for x in set(l)).most_common(100)]
XT = pd.DataFrame({k: ipr.apply(lambda l, k=k: float(k in l)).to_numpy() for k in top})
pd.concat([XI, XT], axis=1).assign(accession=P.acc.values).to_csv(out / "interpro_migration_features.tsv.gz", sep="\t", index=False)
EMB = RES / "34_esm2_embeddings"; Eall = np.load(EMB / "embeddings_esm2_t12_35M_human.npy").astype(np.float32); accs = (EMB / "accessions.txt").read_text().split()
if (EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").exists():
    Eall = np.vstack([Eall, np.load(EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").astype(np.float32)]); accs += (EMB / "accessions_atlas_extra.txt").read_text().split()
ix = {a: i for i, a in enumerate(accs)}; Emb = Eall[[ix[a] for a in P.acc]]
obs, th = P.obs.to_numpy(), P.mw_kda.to_numpy()
folds = list(GroupKFold(5).split(X, y, groups))
Xc = np.hstack([X, XI.to_numpy(float)]); Xt = np.hstack([X, XI.to_numpy(float), XT.to_numpy(float)])
def zs(a, tr): mu, sd = a[tr].mean(0), a[tr].std(0) + 1e-6; return (a - mu) / sd
def gbm(): return HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0)
def mlp(seed): return MLPRegressor(hidden_layer_sizes=(256, 64), alpha=1e-1, learning_rate_init=1e-3, max_iter=400, early_stopping=True, validation_fraction=0.1, n_iter_no_change=20, random_state=seed)
NSEED = 3
def run_fold(tr, te):
    o = {}
    Ez = zs(Emb, tr)
    for k, XX in [("17", X), ("ipr_counts", Xc), ("ipr_counts_top100", Xt)]:
        o["gbm_" + k] = gbm().fit(XX[tr], y[tr]).predict(XX[te])
        A_ = np.hstack([Ez, zs(XX, tr)]); o["mlp_" + k] = sum(mlp(s).fit(A_[tr], y[tr]).predict(A_[te]) for s in range(NSEED)) / NSEED
    return te, o
pred = {}
for te, o in Parallel(n_jobs=5)(delayed(run_fold)(tr, te) for tr, te in folds):
    for k, v in o.items(): pred.setdefault(k, np.zeros(len(y)))[te] = v
for k in ["17", "ipr_counts", "ipr_counts_top100"]: pred["ens_" + k] = (pred["gbm_" + k] + pred["mlp_" + k]) / 2
def within(p): return np.abs(obs / (th * 2 ** p) - 1) <= 0.10
rows = []
for k, p in pred.items():
    w = within(p); r = dict(model=k, pct_within10=100 * float(w.mean()), R2=float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)))
    fam = k.split("_")[0]; base = f"{fam}_17"
    if k != base:
        d = w.astype(float) - within(pred[base]).astype(float); bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)]
        r.update(vs=base, diff_pp=100 * float(d.mean()), ci_lo=100 * float(np.percentile(bs, 2.5)), ci_hi=100 * float(np.percentile(bs, 97.5)))
    rows.append(r)
T = pd.DataFrame(rows); T.to_csv(out / "interpro_migration_model_comparison.tsv", sep="\t", index=False); S["interpro_migration"] = rows
print(T.to_string(), flush=True)

# ---- D. tissue proteomes (PaxDb re-processing of Wang 2019 / Jiang 2020) vs HPA RNA
import zipfile, glob
links = pd.read_csv(zipfile.ZipFile(REV / "inputs/paxdb/raw/paxdb-uniprot-links-v6.1.zip").open("paxdb-uniprot-links-v6.1/paxdb-uniprot-links-v6.1.tsv"), sep="\t", header=None,
                    names=["sid", "entry"], dtype=str)
links = links[links.sid.str.startswith("9606.")]; e2a = dict(zip(df.entry_name.astype(str), df.acc)); s2a = {s: e2a[e] for s, e in zip(links.sid, links.entry) if e in e2a}
rna = pd.read_csv(zipfile.ZipFile(REV / "inputs/hpa_rna_tissue_consensus.tsv.zip").open("rna_tissue_consensus.tsv"), sep="\t")
g2a = df.drop_duplicates("g").set_index("g").acc.to_dict(); rna["acc"] = rna["Gene name"].str.upper().map(g2a)
mw = df.set_index("acc").mw_kda
def norm(t): return re.sub(r"[^a-z]", "", t.lower())
RN = {norm(t): set(g.acc[g.nTPM >= 1].dropna()) for t, g in rna.groupby("Tissue")}
ALIAS = {"fat": "adiposetissue", "heart": "heartmuscle", "brain": "cerebralcortex", "braincortex": "cerebralcortex", "thyroid": "thyroidgland", "prostate": "prostate",
         "colonsigmoid": "colon", "colontransverse": "colon", "esophagusmucosa": "esophagus", "skinsunexposedlowerleg": "skin", "skinnotsunexposedsuprapubic": "skin",
         "adrenalgland": "adrenalgland", "salivarygland": "salivarygland", "urinarybladder": "urinarybladder", "smoothmuscle": "smoothmuscle"}
allm = np.sort(mw.to_numpy(float))
def n_within(sub, q):
    sm = np.sort(mw.reindex(list(sub)).dropna().to_numpy(float)); qq = mw.reindex(list(q)).dropna().to_numpy(float)
    return np.searchsorted(sm, qq * 1.05, "right") - np.searchsorted(sm, qq * 0.95, "left") - 1
tr_ = []
for f in sorted(glob.glob(str(REV / "inputs/paxdb/raw/9606/9606-PXD0*_*.txt"))):
    name = Path(f).name; study = "Wang 2019 MSB" if "Wang" in name else ("Jiang 2020 Cell" if "Jiang" in name else None)
    if study is None: continue
    tis = re.sub(r"-ppm\.txt$|\.txt$", "", name.split("proteome_")[-1] if "Wang" in name else name.split("2020_")[-1])
    prot = set()
    for line in open(f):
        if line.startswith("#"): continue
        r = line.rstrip("\n").split("\t")
        if len(r) >= 3 and r[1] in s2a:
            try:
                if float(r[2]) > 0: prot.add(s2a[r[1]])
            except ValueError: pass
    key = ALIAS.get(norm(tis), norm(tis)); R_ = RN.get(key)
    r = dict(study=study, tissue=tis, hpa_tissue=key if R_ is not None else "", n_protein_detected=len(prot), pct_atlas=100 * len(prot) / len(df))
    if R_ is not None:
        both = prot & R_
        r.update(n_rna_detected=len(R_), pct_rna_detected_also_protein=100 * len(both) / max(len(R_), 1), pct_protein_detected_also_rna=100 * len(both) / max(len(prot), 1),
                 median_candidates_rna=float(np.median(n_within(R_, both))), median_candidates_protein=float(np.median(n_within(prot, both))),
                 median_candidates_proteome=float(np.median(n_within(set(df.acc), both))))
    tr_.append(r)
TR = pd.DataFrame(tr_); TR.to_csv(out / "tissue_protein_vs_rna.tsv", sep="\t", index=False)
S["tissue_proteomes"] = TR.groupby("study").agg(n_tissues=("tissue", "size"), median_detected=("n_protein_detected", "median"),
                                                 median_pct_rna_also_protein=("pct_rna_detected_also_protein", "median"),
                                                 median_candidates_rna=("median_candidates_rna", "median"), median_candidates_protein=("median_candidates_protein", "median"),
                                                 median_candidates_proteome=("median_candidates_proteome", "median")).reset_index().to_dict("records")
anyp = set()
print(TR.to_string(), flush=True)
(out / "summary.json").write_text(json.dumps(S, indent=1, default=str))
