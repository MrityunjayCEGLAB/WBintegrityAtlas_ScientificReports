"""Step 53b: what non-human data exist for the five other atlas species, and can the human gel-mass data be transferred?

Inputs: step 53a downloads (UniProt per proteome, PaxDb v6.1, Antibody Registry sample), step 53c ESM-2 embeddings, inputs/observed_mw (PUMBA NIH3T3,
ESBL mpkCCD, SWISS-2DPAGE; assembled for the human analyses), inputs/yeast_ghaemmaghami2003 (TAP-western detection calls).
Analyses (outputs -> results/53_other_species_resources/):
  1. coverage.tsv - per species: atlas proteins; UniProt protein existence (PE1-5); Antibodypedia (UniProt cross-reference) and ABCD antibodies;
     measured gel masses; PaxDb abundance datasets (any / tissue-resolved); Antibody Registry sample (share of the random Swiss-Prot genes of step 53a with >=1 record
     whose target name is the gene and whose target-species list names the species); yeast TAP-western detection.
  2. paxdb_tissues.tsv + paxdb_sample_check.tsv - per species and PaxDb organ dataset: proteins detected; for proteins detected in that tissue, median
     number of other proteins within +-5% of their mass in the whole proteome vs among proteins detected in the same tissue (what a sample check would
     narrow to). Integrated (PaxDb-weighted) organ datasets and the whole-organism dataset are used.
  3. mouse_gel_mass_transfer.tsv - does the human-trained migration model transfer to mouse? Models fitted on all 7,648 human PUMBA proteins exactly as
     deployed (step 35: gradient boosting on 17 features; MLP on ESM-2 embedding + 17 features, 5 seeds; ensemble = mean) are applied to mouse proteins
     with measured masses: PUMBA NIH3T3 (same lab pipeline, independent cells/species; reproducible = 3 runs, log10 SD <= 0.05), ESBL mpkCCD
     (independent lab; ratio 0.33-3 kept), SWISS-2DPAGE (2-D gels) and yeast SWISS-2DPAGE. Primary metric: share within 10% of the measured mass;
     paired bootstrap 95% CI (2,000 resamples) of the difference vs the theoretical mass.
  4. ortholog_gel_shift_transfer.tsv - for human-mouse orthologue pairs (same gene symbol, both Swiss-Prot; as step 14) measured in both PUMBA sets: does
     the human observed/theoretical ratio predict the mouse one? Predicted mouse apparent mass = mouse theoretical x human ratio; stratified by global
     sequence identity (Biopython PairwiseAligner, BLOSUM62, gap open -10, extend -0.5; identity = identical positions / longer length).
     Same comparison on ESBL (independent lab)."""
import sys, json, re, gzip, io, zipfile, glob, math, urllib.parse
from pathlib import Path
HERE = Path(__file__).parent
if len(sys.argv) > 1 and sys.argv[1] == "registry":      # quick mode: only the Antibody Registry sample tables (run once the step 53a registry download is complete)
    sys.path.insert(0, str(HERE)); import numpy as np, pandas as pd
    from common import SPECIES, REV, RES
    out = RES / "53_other_species_resources"
    REGNAME = dict(human=r"\bhuman\b", mouse=r"\bmouse\b|murine", cow=r"bovine|\bcow\b", chicken=r"chicken|avian", fruitfly=r"drosophila|melanogaster|fruit ?fly|\bfly\b", yeast=r"yeast|cerevisiae")
    rows = []
    for sp in ["human", "mouse", "cow", "chicken", "fruitfly", "yeast"]:
        d = REV / "inputs/antibody_registry_species/raw" / sp
        if not (d / "_sample_genes.txt").exists(): continue
        pat = re.compile(REGNAME[sp], re.I); R = []
        for g in (d / "_sample_genes.txt").read_text().split():
            files = sorted(d.glob(glob.escape(urllib.parse.quote(g, safe="")) + "__p*.json"))
            if not files: continue
            recs = [r for f in files for r in json.loads(f.read_text()).get("items", [])]; tot = json.loads(files[0].read_text()).get("totalElements", 0)
            hit = [r for r in recs if str(r.get("abTarget") or "").strip().upper() == g.upper()]
            R.append(dict(gene=g, n_total_hits=tot, capped=tot > len(recs), n_target_match=len(hit), n_target_match_species=sum(any(pat.search(str(t)) for t in (r.get("targetSpecies") or [])) for r in hit)))
        R = pd.DataFrame(R); R.to_csv(out / f"registry_sample_{sp}.tsv", sep="\t", index=False)
        rows.append(dict(species=sp, genes_sampled=len((d / "_sample_genes.txt").read_text().split()), genes_queried=len(R), pct_genes_with_target_match=100 * float((R.n_target_match > 0).mean()),
                         pct_genes_with_species_reactive_record=100 * float((R.n_target_match_species > 0).mean()), median_species_records=float(R.n_target_match_species.median()),
                         pct_queries_capped_at_500=100 * float(R.capped.mean())))
    T = pd.DataFrame(rows); T.to_csv(out / "registry_sample_summary.tsv", sep="\t", index=False); print(T.round(1).to_string()); sys.exit()
src24 = open(HERE / "24_migration_classes_relative_tolerance.py").read(); g24 = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(src24[: src24.index('pred = {"ridge"')], g24)
X, y, P, np, pd, RES, seqfeat, FEAT = g24["X"], g24["y"], g24["P"], g24["np"], g24["pd"], g24["RES"], g24["seqfeat"], g24["FEAT"]
sys.path.insert(0, str(HERE))
from common import SPECIES, REV, load_atlas
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from scipy.stats import spearmanr, pearsonr
out = RES / "53_other_species_resources"; out.mkdir(parents=True, exist_ok=True)
UNI = REV / "inputs/uniprot_other_species/raw"; PAX = REV / "inputs/paxdb/raw"
SPS = ["human", "mouse", "cow", "chicken", "fruitfly", "yeast"]
PAXTAX = dict(human="9606", mouse="10090", cow="9913", chicken="9031", fruitfly="7227", yeast="4932")
REGNAME = dict(human=r"\bhuman\b", mouse=r"\bmouse\b|murine", cow=r"bovine|\bcow\b", chicken=r"chicken|avian", fruitfly=r"drosophila|melanogaster|fruit ?fly|\bfly\b",
               yeast=r"yeast|cerevisiae")
S = {}
rng = np.random.default_rng(53)


def boot_diff(a, b, n=2000):
    d = a.astype(float) - b.astype(float); bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(n)]
    return 100 * float(d.mean()), 100 * float(np.percentile(bs, 2.5)), 100 * float(np.percentile(bs, 97.5))


def read_fasta(path):
    s, a = {}, None
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"): a = line.split("|")[1]; s[a] = []
            elif a: s[a].append(line.strip())
    return {k: "".join(v) for k, v in s.items()}


# 1. coverage per species
atlas, U = {}, {}
for sp in SPS:
    A = load_atlas(sp); A["acc"] = A.accession.astype(str); atlas[sp] = A
    u = pd.read_csv(UNI / f"{sp}_features.tsv.gz", sep="\t", dtype=str).fillna("")
    U[sp] = u[u.Entry.isin(set(A.acc))].set_index("Entry")
PEMAP = {"Evidence at protein level": 1, "Evidence at transcript level": 2, "Inferred from homology": 3, "Predicted": 4, "Uncertain": 5}


def antibodypedia_counts(sp):
    f = UNI / f"{sp}_antibodypedia.json.gz"; d = {}
    try: res = json.loads(gzip.open(f).read()).get("results", [])
    except Exception: res = []
    for e in res:
        for x in e.get("uniProtKBCrossReferences", []):
            if x.get("database") != "Antibodypedia": continue
            for p in x.get("properties", []):
                m = re.match(r"(\d+) antibod", p.get("value", ""))
                if m: d[e["primaryAccession"]] = d.get(e["primaryAccession"], 0) + int(m.group(1))
    return d


# PaxDb: STRING id -> UniProt entry name -> atlas accession
links = pd.read_csv(zipfile.ZipFile(PAX / "paxdb-uniprot-links-v6.1.zip").open("paxdb-uniprot-links-v6.1/paxdb-uniprot-links-v6.1.tsv"), sep="\t", header=None,
                    names=["string_id", "entry_name"], dtype=str)
links["tax"] = links.string_id.str.split(".").str[0]


def paxdb_tables(sp):
    tax = PAXTAX[sp]; A = atlas[sp]; e2a = dict(zip(A.entry_name.astype(str), A.acc))
    lk = links[links.tax == tax]; s2a = {s: e2a[e] for s, e in zip(lk.string_id, lk.entry_name) if e in e2a}
    rows, det = [], {}
    for f in sorted(glob.glob(str(PAX / tax / f"{tax}-*"))):
        head = {}; body = []
        for line in open(f, errors="replace"):
            if line.startswith("#"):
                m = re.match(r"#(\w+):\s*(.*)", line.strip())
                if m: head[m.group(1)] = m.group(2)
            else: body.append(line.rstrip("\n").split("\t"))
        acc = set()
        for r in body:
            if len(r) >= 3 and r[1] in s2a:
                try:
                    if float(r[2]) > 0: acc.add(s2a[r[1]])
                except ValueError: pass
        name = Path(f).name
        rows.append(dict(species=sp, file=name, organ=head.get("organ", ""), integrated=head.get("integrated", "") == "true", score=head.get("score", ""),
                         n_atlas_proteins_detected=len(acc), pct_atlas=100 * len(acc) / len(A)))
        det[name] = acc
    return pd.DataFrame(rows), det


# Antibody Registry sample (step 53a)
def registry_sample(sp):
    d = REV / "inputs/antibody_registry_species/raw" / sp
    if not (d / "_sample_genes.txt").exists(): return None
    genes = (d / "_sample_genes.txt").read_text().split(); pat = re.compile(REGNAME[sp], re.I); rows = []
    for g in genes:
        files = sorted(d.glob(glob.escape(urllib.parse.quote(g, safe="")) + "__p*.json"))
        if not files: continue
        recs = []
        for f in files: recs += json.loads(f.read_text()).get("items", [])
        tot = json.loads(files[0].read_text()).get("totalElements", 0)
        hit = [r for r in recs if str(r.get("abTarget") or "").strip().upper() == g.upper()]
        hit_sp = [r for r in hit if any(pat.search(str(t)) for t in (r.get("targetSpecies") or []))]
        rows.append(dict(gene=g, n_total_hits=tot, capped=tot > len(recs), n_target_match=len(hit), n_target_match_species=len(hit_sp)))
    return pd.DataFrame(rows)


obs_all = pd.read_csv(REV / "inputs/observed_mw/observed_mw_merged.tsv", sep="\t", dtype={"uniprot_accession": str})
gh = pd.read_csv(REV / "inputs/yeast_ghaemmaghami2003/raw/ghaemmaghami2003_supp_data.csv")
cov, paxrows, paxdet, regs = [], [], {}, {}
for sp in SPS:
    A = atlas[sp]; u = U[sp]; n = len(A)
    pe = u["Protein existence"].map(PEMAP).reindex(A.acc)
    ab = antibodypedia_counts(sp); abv = A.acc.map(lambda a: ab.get(a, 0))
    T, det = paxdb_tables(sp); paxrows.append(T); paxdet[sp] = det
    tissue = T[(T.integrated) & (T.organ != "WHOLE_ORGANISM")]
    any_pax = set().union(*det.values()) if det else set()
    om = obs_all[(obs_all.species == sp) & obs_all.uniprot_accession.isin(set(A.acc))]
    R = registry_sample(sp); regs[sp] = R
    r = dict(species=sp, n_atlas=n, n_swissprot=int((u.Reviewed == "reviewed").sum()))
    for k in range(1, 6): r[f"PE{k}"] = int((pe == k).sum())
    r["pct_PE1"] = 100 * float((pe == 1).mean())
    r.update(antibodypedia_proteins=int((abv > 0).sum()), antibodypedia_pct=100 * float((abv > 0).mean()), antibodypedia_median_if_any=float(abv[abv > 0].median()) if (abv > 0).any() else 0,
             abcd_proteins=int((u.ABCD != "").sum()),
             measured_gel_mass_proteins=int(om.uniprot_accession.nunique()), measured_gel_mass_sources=";".join(f"{s.split(' (')[0]}:{k}" for s, k in om.groupby("source").uniprot_accession.nunique().items()),
             paxdb_datasets=len(T), paxdb_integrated_organs=len(tissue), paxdb_any_dataset_proteins=len(any_pax), paxdb_any_dataset_pct=100 * len(any_pax) / n,
             paxdb_median_organ_coverage_pct=float(tissue.pct_atlas.median()) if len(tissue) else 0.0,
             paxdb_organs=";".join(sorted(tissue.organ)))
    if R is not None and len(R):
        r.update(registry_sample_genes=len(R), registry_pct_genes_with_target_match=100 * float((R.n_target_match > 0).mean()),
                 registry_pct_genes_with_species_reactive=100 * float((R.n_target_match_species > 0).mean()),
                 registry_median_species_records=float(R.n_target_match_species.median()), registry_pct_capped=100 * float(R.capped.mean()))
        R.to_csv(out / f"registry_sample_{sp}.tsv", sep="\t", index=False)
    if sp == "yeast":
        e2a = dict(zip(A.entry_name.astype(str), A.acc)); lk = links[links.tax == "4932"]
        orf2a = {s.split(".", 1)[1]: e2a[e] for s, e in zip(lk.string_id, lk.entry_name) if e in e2a}
        gh["acc"] = gh.ORF.map(orf2a); tap = gh[gh["Observed Expression"].isin(["TAP", "Both"])]
        r.update(tap_western_detected_orfs=int(len(tap)), tap_western_detected_atlas=int(tap.acc.nunique()), tap_western_detected_pct_atlas=100 * tap.acc.nunique() / n,
                 tap_western_orfs_mapped=int(gh.acc.notna().sum()))
    cov.append(r)
C = pd.DataFrame(cov); C.to_csv(out / "coverage.tsv", sep="\t", index=False)
PX = pd.concat(paxrows); PX.to_csv(out / "paxdb_tissues.tsv", sep="\t", index=False)
S["coverage"] = C.to_dict("records")
print(C.T.to_string(), flush=True)

# 2. sample check with PaxDb tissue detection
sc = []
for sp in SPS:
    A = atlas[sp]; mw = A.mw_kda.to_numpy(float); acc = A.acc.to_numpy(); order = np.argsort(mw); smw = mw[order]
    def n_within(sub_mask, q):          # for proteins q (indices), number of other proteins in sub_mask within +-5% of their mass
        sm = np.sort(mw[sub_mask]); lo = np.searchsorted(sm, mw[q] * 0.95, "left"); hi = np.searchsorted(sm, mw[q] * 1.05, "right"); return hi - lo - 1
    T = PX[(PX.species == sp) & PX.integrated]
    for _, t in T.iterrows():
        dset = paxdet[sp][t.file]
        if len(dset) < 200: continue
        m = A.acc.isin(dset).to_numpy(); q = np.where(m)[0]
        a_all = n_within(np.ones(len(A), bool), q); a_t = n_within(m, q)
        sc.append(dict(species=sp, organ=t.organ, n_detected=int(m.sum()), pct_atlas=100 * m.mean(), median_candidates_proteome=float(np.median(a_all)),
                       median_candidates_tissue=float(np.median(a_t)), median_pct_remaining=100 * float(np.median(a_t / np.maximum(a_all, 1)))))
SC = pd.DataFrame(sc); SC.to_csv(out / "paxdb_sample_check.tsv", sep="\t", index=False)
S["sample_check_by_species"] = SC.groupby("species").agg(n_organs=("organ", "size"), median_pct_atlas=("pct_atlas", "median"),
                                                          median_pct_remaining=("median_pct_remaining", "median")).reset_index().to_dict("records")
print(SC.groupby("species")[["pct_atlas", "median_candidates_proteome", "median_candidates_tissue", "median_pct_remaining"]].median().to_string(), flush=True)

# 3. human-trained migration model applied to mouse and yeast
EMB = RES / "34_esm2_embeddings"; Eall = np.load(EMB / "embeddings_esm2_t12_35M_human.npy").astype(np.float32); accs = (EMB / "accessions.txt").read_text().split()
if (EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").exists():
    Eall = np.vstack([Eall, np.load(EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").astype(np.float32)]); accs += (EMB / "accessions_atlas_extra.txt").read_text().split()
ix = {a: i for i, a in enumerate(accs)}; Emb = Eall[[ix[a] for a in P.acc]]
USE_ESM = (out / "esm2/embeddings_esm2_t12_35M_other_species.npy").exists()   # without the step 53c embeddings the transfer test uses gradient boosting (17 features) only
if USE_ESM: OE = np.load(out / "esm2/embeddings_esm2_t12_35M_other_species.npy").astype(np.float32); oacc = (out / "esm2/accessions_other_species.txt").read_text().split(); oix = {a: i for i, a in enumerate(oacc)}
mu, sd = X.mean(0), X.std(0) + 1e-6; emu, esd = Emb.mean(0), Emb.std(0) + 1e-6
def mlp(seed): return MLPRegressor(hidden_layer_sizes=(256, 64), alpha=1e-1, learning_rate_init=1e-3, max_iter=400, early_stopping=True, validation_fraction=0.1, n_iter_no_change=20, random_state=seed)
gbm = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0).fit(X, y)
mlps = [mlp(s).fit(np.hstack([(Emb - emu) / esd, (X - mu) / sd]), y) for s in range(5)] if USE_ESM else []
pI_med = P.pI.median()
seq_m = read_fasta(REV / "inputs/mouse_UP000000589_10090_current_release.fasta.gz"); seq_y = read_fasta(SPECIES["yeast"]["fasta"])
FT = {sp: pd.read_csv(UNI / f"{sp}_features.tsv.gz", sep="\t", dtype=str).fillna("").set_index("Entry") for sp in ["mouse", "yeast"]}


def features(sp, accl):
    seqs = seq_m if sp == "mouse" else seq_y; F = FT[sp].reindex(accl).fillna("")
    SF = pd.DataFrame([seqfeat(seqs.get(a, "")) for a in accl]); la = F["Subcellular location [CC]"]
    mw = pd.to_numeric(F.Mass, errors="coerce").to_numpy() / 1000
    Xo = pd.DataFrame(dict(logmw=np.log(mw), gravy=SF.gravy, pI=SF.pI.fillna(pI_med), frac_acidic=SF.frac_acidic, frac_basic=SF.frac_basic, frac_P=SF.frac_P,
                           frac_disorder_promoting=SF.frac_disorder_promoting, frac_aromatic=SF.frac_aromatic, frac_C=SF.frac_C, sig=(F["Signal peptide"] != "").astype(float).to_numpy(),
                           n_glyco=np.log1p(F.Glycosylation.str.count("CARBOHYD")).to_numpy(), prop=(F.Propeptide != "").astype(float).to_numpy(),
                           transit=(F["Transit peptide"] != "").astype(float).to_numpy(), lipid=(F.Lipidation != "").astype(float).to_numpy(),
                           single=la.str.contains("Single-pass", case=False).astype(float).to_numpy(), multi=la.str.contains("Multi-pass", case=False).astype(float).to_numpy(),
                           secreted=la.str.contains("Secreted", case=False).astype(float).to_numpy()))[FEAT].to_numpy(float)
    return Xo, mw


def predict(sp, accl):
    Xo, mw = features(sp, accl); pg = gbm.predict(Xo)
    if not USE_ESM: return mw, pg, np.full(len(pg), np.nan), pg            # without embeddings the 'ensemble' columns are the gradient-boosting model
    Eo = OE[[oix[a] for a in accl]]; pm = np.mean([m.predict(np.hstack([(Eo - emu) / esd, (Xo - mu) / sd])) for m in mlps], axis=0)
    return mw, pg, pm, (pg + pm) / 2


sets = {}
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pm_ = pu[(pu.organism == "mouse") & (pu.n_runs >= 3) & (pu.log10_sd <= 0.05)]
sets["mouse PUMBA NIH3T3 (reproducible)"] = ("mouse", pm_[["accession", "apparent_mw_kda_median"]].rename(columns={"apparent_mw_kda_median": "obs"}))
es = obs_all[(obs_all.species == "mouse") & obs_all.source.str.startswith("ESBL")].copy(); es = es[(es.ratio_observed_calculated >= 1 / 3) & (es.ratio_observed_calculated <= 3)]
sets["mouse ESBL mpkCCD (ratio 0.33-3)"] = ("mouse", es[["uniprot_accession", "observed_mw_kda"]].rename(columns={"uniprot_accession": "accession", "observed_mw_kda": "obs"}))
s2 = obs_all[(obs_all.species == "mouse") & obs_all.source.str.startswith("SWISS")]
sets["mouse SWISS-2DPAGE"] = ("mouse", s2[["uniprot_accession", "observed_mw_kda"]].rename(columns={"uniprot_accession": "accession", "observed_mw_kda": "obs"}))
sp2 = pd.read_csv(REV / "inputs/observed_mw/derived/swiss2dpage_spots.tsv", sep="\t"); sy = sp2[sp2.taxid == 559292].groupby("accession").apparent_mw_da.median().div(1000).reset_index()
sets["yeast SWISS-2DPAGE"] = ("yeast", sy.rename(columns={"apparent_mw_da": "obs"}))
S["model_used"] = "GBM17 + ESM-2 MLP ensemble" if USE_ESM else "gradient boosting, 17 features (ESM-2 embeddings for mouse not computed: stopped for time)"
mt, preds_out = [], []
for name, (sp, D) in sets.items():
    D = D.drop_duplicates("accession"); D = D[(D.accession.isin(oix) if USE_ESM else True) & D.accession.isin(FT[sp].index)].reset_index(drop=True)
    if len(D) < 10: continue
    mw, pg, pmm, pe = predict(sp, list(D.accession)); ok = np.isfinite(mw); D, mw, pg, pmm, pe = D[ok].reset_index(drop=True), mw[ok], pg[ok], pmm[ok], pe[ok]
    o = D.obs.to_numpy(float); w = lambda p: np.abs(o / (mw * 2 ** p) - 1) <= 0.10; w0 = np.abs(o / mw - 1) <= 0.10
    r = dict(dataset=name, n=len(D), pct_within10_theoretical=100 * float(w0.mean()), pct_within10_gbm17=100 * float(w(pg).mean()), pct_within10_ensemble_or_gbm=100 * float(w(pe).mean()),
             pct_within20_theoretical=100 * float((np.abs(o / mw - 1) <= 0.2).mean()), pct_within20_ensemble=100 * float((np.abs(o / (mw * 2 ** pe) - 1) <= 0.2).mean()),
             spearman_pred_vs_obs_shift=float(spearmanr(pe, np.log2(o / mw))[0]))
    r["diff_ens_vs_theor_pp"], r["ci_lo"], r["ci_hi"] = boot_diff(w(pe), w0); r["diff_gbm_vs_theor_pp"], r["ci_lo_gbm"], r["ci_hi_gbm"] = boot_diff(w(pg), w0)
    mt.append(r); preds_out.append(D.assign(dataset=name, mw_kda=mw, pred_l2r_gbm=pg, pred_l2r_mlp=pmm, pred_l2r_ens=pe, pred_apparent_kda=mw * 2 ** pe))
MT = pd.DataFrame(mt); MT.to_csv(out / "mouse_gel_mass_transfer.tsv", sep="\t", index=False); pd.concat(preds_out).to_csv(out / "mouse_yeast_predictions.tsv.gz", sep="\t", index=False)
human_cv = pd.read_csv(RES / "35_neural_migration_model/migration_models_cv.tsv", sep="\t").set_index("key")
S["transfer"] = dict(table=MT.to_dict("records"), human_cv_reference=dict(theoretical=float(human_cv.loc["f", "pct_within10_theoretical"]), ensemble=float(human_cv.loc["f", "pct_within10_predicted"])))
print(MT.round(2).T.to_string(), flush=True)

# 4. orthologue transfer of the human gel shift
from Bio import Align
from Bio.Align import substitution_matrices
al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "global"
seq_h = g24["seqs"]
H = P[["acc", "g", "mw_kda", "obs"]].copy(); H["rev"] = H.acc.map(U["human"]["Reviewed"]); H = H[H.rev == "reviewed"].drop_duplicates("g")
Hratio = dict(zip(H.g, H.obs / H.mw_kda)); Hacc = dict(zip(H.g, H.acc)); Hobs = dict(zip(H.g, H.obs))
um = FT["mouse"]; mg = um[(um.Reviewed == "reviewed") & (um["Gene Names (primary)"] != "")]; m2g = dict(zip(mg.index, mg["Gene Names (primary)"].str.upper()))


def ident(a, b):
    sa, sb = seq_h.get(a, ""), seq_m.get(b, "")
    if not sa or not sb: return np.nan
    ok = set("ARNDCQEGHILKMFPSTWYVBZX"); sa = "".join(c if c in ok else "X" for c in sa); sb = "".join(c if c in ok else "X" for c in sb)
    aln = al.align(sa, sb)[0]; c = aln.counts(); return c.identities / max(len(sa), len(sb))


ot, ot_pairs = [], []
for name in ["mouse PUMBA NIH3T3 (reproducible)", "mouse ESBL mpkCCD (ratio 0.33-3)"]:
    D = sets[name][1].drop_duplicates("accession").copy(); D["g"] = D.accession.map(m2g); D = D[D.g.isin(Hratio)].reset_index(drop=True)
    D["mw_m"] = pd.to_numeric(um.reindex(D.accession).Mass.to_numpy(), errors="coerce") / 1000
    D["h_acc"] = D.g.map(Hacc); D["h_ratio"] = D.g.map(Hratio); D["h_obs"] = D.g.map(Hobs)
    from joblib import Parallel, delayed
    D["identity"] = Parallel(n_jobs=16, batch_size=64)(delayed(ident)(a, b) for a, b in zip(D.h_acc, D.accession))
    D = D[np.isfinite(D.mw_m)]; o = D.obs.to_numpy(float); mw = D.mw_m.to_numpy(float)
    # human ensemble model prediction for the same mouse proteins (only those with embeddings)
    okm = D.accession.isin(oix).to_numpy() if USE_ESM else np.ones(len(D), bool); pe = np.full(len(D), np.nan)
    if okm.any(): pe[okm] = predict("mouse", list(D.accession[okm]))[3]
    D["pred_ens"] = pe
    for lab, sel in [("all", np.ones(len(D), bool)), ("identity >= 0.90", D.identity >= 0.9), ("identity 0.70-0.90", (D.identity >= 0.7) & (D.identity < 0.9)),
                     ("identity < 0.70", D.identity < 0.7), ("|human ratio - 1| > 0.20 (strong human shift)", np.abs(D.h_ratio - 1) > 0.2)]:
        sel = np.asarray(sel) & okm
        if sel.sum() < 20: continue
        oo, mm = o[sel], mw[sel]; w0 = np.abs(oo / mm - 1) <= 0.1; wt = np.abs(oo / (mm * D.h_ratio.to_numpy()[sel]) - 1) <= 0.1
        wh = np.abs(oo / D.h_obs.to_numpy()[sel] - 1) <= 0.1; we = np.abs(oo / (mm * 2 ** pe[sel]) - 1) <= 0.1
        r = dict(dataset=name, subset=lab, n=int(sel.sum()), median_identity=float(D.identity[sel].median()),
                 spearman_log_ratio_h_vs_m=float(spearmanr(np.log2(D.h_ratio[sel]), np.log2(oo / mm))[0]),
                 pearson_log_ratio_h_vs_m=float(pearsonr(np.log2(D.h_ratio[sel]), np.log2(oo / mm))[0]),
                 pct_within10_theoretical=100 * float(w0.mean()), pct_within10_human_ratio_transfer=100 * float(wt.mean()),
                 pct_within10_human_observed_mass=100 * float(wh.mean()), pct_within10_human_model=100 * float(we.mean()))
        r["diff_transfer_vs_theor_pp"], r["ci_lo"], r["ci_hi"] = boot_diff(wt, w0); r["diff_transfer_vs_model_pp"], r["ci_lo_vs_model"], r["ci_hi_vs_model"] = boot_diff(wt, we)
        ot.append(r)
    ot_pairs.append(D.assign(dataset=name))
OT = pd.DataFrame(ot); OT.to_csv(out / "ortholog_gel_shift_transfer.tsv", sep="\t", index=False)
pd.concat(ot_pairs).to_csv(out / "ortholog_pairs.tsv.gz", sep="\t", index=False)
S["ortholog_transfer"] = OT.to_dict("records")
print(OT.round(2).T.to_string(), flush=True)
(out / "summary.json").write_text(json.dumps(S, indent=1, default=float))
