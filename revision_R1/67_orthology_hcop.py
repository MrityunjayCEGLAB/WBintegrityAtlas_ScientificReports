"""Step 67: curated orthology for the cross-species analyses, in place of matching by gene symbol.

Orthologues are taken from HCOP, the HGNC Comparison of Orthology Predictions (inputs/hcop_orthology; files of 1 Oct 2026), which collates the predictions of
Ensembl Compara, EggNOG, HomoloGene, Inparanoid, NCBI Gene, OMA, OrthoDB, OrthoMCL, PANTHER, PhylomeDB, TreeFam and the species nomenclature committees.
Each species gene is linked to its UniProt atlas entry through its own official symbol (MGI, FlyBase, SGD; for yeast also the systematic ORF name).

Definition used throughout: a human-species protein pair is an orthologue pair when at least three HCOP resources support it and each protein is the other's
best-supported partner, uniquely (reciprocal one-to-one). The analyses of steps 14 (priority-class agreement, Cohen's kappa), 53b part 4 (transfer of the
human gel shift to mouse, PUMBA NIH3T3 and ESBL mpkCCD) and 58 (coverage of the other species by measured human gel masses) are repeated on these pairs;
sequence identity is computed as in steps 53b/58 (Biopython PairwiseAligner, global, BLOSUM62, gap open -10, extend -0.5; identities / longer length).
Pairs matched by identical gene symbol (step 14) are compared with the curated pairs, and the mass distributions of the curated pairs are compared
between species (Jensen-Shannon divergence on 2-kDa bins, Wasserstein distance; cf. step 24, part D).
Outputs: results/67_orthology/ (pairs_<species>.tsv.gz, ortholog_transfer_hcop.tsv, mouse_gel_shift_transfer_hcop.tsv, coverage_other_species_hcop.tsv,
symbol_vs_hcop.tsv, identity_measured_<species>.tsv.gz, mouse_pairs_<dataset>.tsv.gz, orthologue_mass_divergence_hcop.tsv, summary.json)."""
import gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbr_engine import load_atlas, cohen_kappa, SPECIES, ecn_at
from wbr_pipeline import fasta_flags

from common import REV, RES; OUT = RES / "67_orthology"; OUT.mkdir(parents=True, exist_ok=True)
HC = REV / "inputs/hcop_orthology"
FILES = {"mouse": "human_mouse_hcop_fifteen_column.txt.gz", "chicken": "human_chicken_hcop_fifteen_column.txt.gz", "cow": "human_cattle_hcop_fifteen_column.txt.gz",
         "fruitfly": "human_fruitfly_hcop_fifteen_column.txt.gz", "yeast": "human_s.cerevisiae_hcop_fifteen_column.txt.gz"}
MIN_SUPPORT = 3
rng = np.random.default_rng(0)


def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open; seqs, acc, buf = {}, None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if acc: seqs[acc] = "".join(buf)
                acc = ln[1:].split("|")[1] if "|" in ln else ln[1:].split()[0]; buf = []
            else: buf.append(ln.strip())
    if acc: seqs[acc] = "".join(buf)
    return seqs


def atlas(sp):
    d = load_atlas(sp).copy(); d["g"] = d.gene_primary.fillna("").astype(str).str.upper()
    fl = fasta_flags(SPECIES[sp]["fasta"]); d["db"] = d.accession.map(fl)
    if "mw_effective_candidate_number" not in d: m = d.mw_kda.to_numpy(float); d["mw_effective_candidate_number"] = ecn_at(m, m, 1.0)
    d["ecn_pct"] = d.mw_effective_candidate_number.rank(pct=True); d["ecn_frac"] = d.mw_effective_candidate_number / len(d)
    return d


H = atlas("human"); h_by_g = {g: a for g, a in zip(H.g, H.accession) if g and g not in {}}
h_by_g = H[H.g != ""].drop_duplicates("g").set_index("g").accession.to_dict()


def hcop_pairs(sp):
    T = pd.read_csv(HC / FILES[sp], sep="\t", dtype=str).fillna("-")
    spc = [c for c in T.columns if c.endswith("_symbol") and not c.startswith("human")][0]; ens = [c for c in T.columns if c.endswith("_ensembl_gene") and not c.startswith("human")][0]
    T["n_support"] = T.support.str.split(",").apply(len)
    O = atlas(sp); o_by_g = O[O.g != ""].drop_duplicates("g").set_index("g").accession.to_dict()
    T["h_acc"] = T.human_symbol.str.upper().map(h_by_g)
    T["o_acc"] = T[spc].str.upper().map(o_by_g)
    T.loc[T.o_acc.isna(), "o_acc"] = T.loc[T.o_acc.isna(), ens].str.upper().map(o_by_g)          # yeast genes without a standard name: systematic ORF
    T = T.dropna(subset=["h_acc", "o_acc"]).sort_values("n_support", ascending=False).drop_duplicates(["h_acc", "o_acc"])
    S = T[T.n_support >= MIN_SUPPORT].copy()
    bh = S.groupby("h_acc").n_support.transform("max"); bo = S.groupby("o_acc").n_support.transform("max")
    B = S[(S.n_support == bh) & (S.n_support == bo)]
    B = B[~B.h_acc.duplicated(keep=False) & ~B.o_acc.duplicated(keep=False)]                       # unique reciprocal best-supported partner
    B = B[["h_acc", "human_symbol", "o_acc", spc, "n_support", "support"]].rename(columns={spc: "species_symbol"})
    B.to_csv(OUT / f"pairs_{sp}.tsv.gz", sep="\t", index=False)
    return B, O, T


def metrics(m):
    dm = (m.mw_kda_h - m.mw_kda_o).abs()
    return dict(n_orthologs=len(m), median_abs_delta_mw_kda=float(dm.median()), pct_within_2kDa=100 * float((dm <= 2).mean()),
                class_concordance_pct=100 * float((m.audit_priority_h == m.audit_priority_o).mean()), kappa_priority_class=cohen_kappa(m.audit_priority_h, m.audit_priority_o),
                pct_human_high_also_high=100 * float((m.audit_priority_o[m.audit_priority_h == "high"] == "high").mean()),
                spearman_ecn_percentile=float(spearmanr(m.ecn_pct_h, m.ecn_pct_o)[0]), median_ecn_frac_ratio=float((m.ecn_frac_o / m.ecn_frac_h).median()))


def boot_kappa(m, R=1000):
    a, b = m.audit_priority_h.to_numpy(), m.audit_priority_o.to_numpy(); n = len(a); ks = []
    for _ in range(R):
        i = rng.integers(0, n, n); ks.append(cohen_kappa(a[i], b[i]))
    return [float(np.percentile(ks, 2.5)), float(np.percentile(ks, 97.5))]


from Bio import Align
from Bio.Align import substitution_matrices
_al = None
def ident(sa, sb):
    global _al
    if _al is None:
        _al = Align.PairwiseAligner(); _al.substitution_matrix = substitution_matrices.load("BLOSUM62"); _al.open_gap_score = -10; _al.extend_gap_score = -0.5; _al.mode = "global"
    if not sa or not sb: return np.nan
    ok = set("ARNDCQEGHILKMFPSTWYVBZX"); sa = "".join(c if c in ok else "X" for c in sa); sb = "".join(c if c in ok else "X" for c in sb)
    c = _al.align(sa, sb)[0].counts(); return c.identities / max(len(sa), len(sb))


seq_h = read_fasta(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz")
obs = pd.read_csv(RES / "22_observed_mw/protein_level_observed_vs_theoretical.tsv", sep="\t"); h_obs = dict(zip(obs.acc, obs.obs)); h_th = dict(zip(obs.acc, obs.mw_kda))
summary, rows, cov, sym = {"min_support": MIN_SUPPORT, "definition": "reciprocal best-supported one-to-one pairs supported by >= 3 HCOP resources"}, [], [], []
PAIRS = {}
for sp in ["mouse", "chicken", "cow", "fruitfly", "yeast"]:
    B, O, T = hcop_pairs(sp); PAIRS[sp] = B
    m = B.merge(H.add_suffix("_h"), left_on="h_acc", right_on="accession_h").merge(O.add_suffix("_o"), left_on="o_acc", right_on="accession_o")
    r = dict(species=sp, matching="HCOP, all entries", **metrics(m)); r["kappa_ci"] = boot_kappa(m); rows.append(r)
    ms = m[(m.db_h == "sp") & (m.db_o == "sp")]
    if len(ms) >= 30: r2 = dict(species=sp, matching="HCOP, Swiss-Prot only", **metrics(ms)); r2["kappa_ci"] = boot_kappa(ms); rows.append(r2)
    # gene-symbol matching of step 14: identical gene symbol, Swiss-Prot entries in both species
    Hs = H[(H.db == "sp") & (H.g != "")].drop_duplicates("g"); Os = O[(O.db == "sp") & (O.g != "")].drop_duplicates("g")
    ms0 = Hs.merge(Os, on="g", suffixes=("_h", "_o"))
    r0 = dict(species=sp, matching="same gene symbol, Swiss-Prot only (previous)", **metrics(ms0)); rows.append(r0)
    hp = set(zip(B.h_acc, B.o_acc)); anyp = set(zip(T.h_acc, T.o_acc))
    sym.append(dict(species=sp, symbol_pairs=len(ms0), symbol_pairs_hcop_orthologue=int(sum((a, b) in hp for a, b in zip(ms0.accession_h, ms0.accession_o))),
                    symbol_pairs_any_hcop_support=int(sum((a, b) in anyp for a, b in zip(ms0.accession_h, ms0.accession_o))), hcop_pairs=len(B),
                    pct_species_proteins_with_orthologue=100 * len(B) / len(O)))
    # coverage by measured human gel masses (step 58, curated pairs)
    if sp != "mouse":
        seq_o = read_fasta(SPECIES[sp]["fasta"]); Bm = B[B.h_acc.isin(h_obs)].reset_index(drop=True)
        Bm["identity"] = Parallel(n_jobs=24, batch_size=32)(delayed(ident)(seq_h.get(a, ""), seq_o.get(b, "")) for a, b in zip(Bm.h_acc, Bm.o_acc))
        Bm.to_csv(OUT / f"identity_measured_{sp}.tsv.gz", sep="\t", index=False)
        cov.append(dict(species=sp, n_proteins=len(O), n_orthologue_pairs=len(B), n_with_measured_human_orthologue=len(Bm),
                        pct_with_measured_human_orthologue=100 * len(Bm) / len(O), median_identity=float(Bm.identity.median()),
                        pct_identity_ge_0_70=100 * float((Bm.identity >= 0.7).mean()), pct_of_all_proteins_transferable_ge_0_70=100 * float((Bm.identity >= 0.7).sum()) / len(O)))
    print(sp, "pairs", len(B), flush=True)
OT = pd.DataFrame(rows); OT.to_csv(OUT / "ortholog_transfer_hcop.tsv", sep="\t", index=False)
SY = pd.DataFrame(sym); SY.to_csv(OUT / "symbol_vs_hcop.tsv", sep="\t", index=False)
CV = pd.DataFrame(cov); CV.to_csv(OUT / "coverage_other_species_hcop.tsv", sep="\t", index=False)

# transfer of the human gel shift to mouse (curated orthologues)
seq_m = read_fasta(REV / "inputs/mouse_UP000000589_10090_current_release.fasta.gz")
Mo = atlas("mouse"); m_mw = dict(zip(Mo.accession, Mo.mw_kda))
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pm_ = pu[(pu.organism == "mouse") & (pu.n_runs >= 3) & (pu.log10_sd <= 0.05)]
obs_all = pd.read_csv(REV / "inputs/observed_mw/observed_mw_merged.tsv", sep="\t", dtype={"uniprot_accession": str})
es = obs_all[(obs_all.species == "mouse") & obs_all.source.str.startswith("ESBL")]; es = es[(es.ratio_observed_calculated >= 1 / 3) & (es.ratio_observed_calculated <= 3)]
sets = {"mouse PUMBA NIH3T3 (reproducible)": pm_[["accession", "apparent_mw_kda_median"]].rename(columns={"apparent_mw_kda_median": "obs"}),
        "mouse ESBL mpkCCD (ratio 0.33-3)": es[["uniprot_accession", "observed_mw_kda"]].rename(columns={"uniprot_accession": "accession", "observed_mw_kda": "obs"})}
pred = pd.read_csv(RES / "53_other_species_resources/mouse_yeast_predictions.tsv.gz", sep="\t")
o2h = dict(zip(PAIRS["mouse"].o_acc, PAIRS["mouse"].h_acc))


def bdiff(a, b, R=2000):
    a, b = np.asarray(a, float), np.asarray(b, float); n = len(a); d = []
    for _ in range(R):
        i = rng.integers(0, n, n); d.append(100 * (a[i].mean() - b[i].mean()))
    return 100 * (a.mean() - b.mean()), float(np.percentile(d, 2.5)), float(np.percentile(d, 97.5))


mt = []
for name, D in sets.items():
    D = D.drop_duplicates("accession").copy(); D["h_acc"] = D.accession.map(o2h); D = D[D.h_acc.isin(h_obs) & D.accession.isin(m_mw)].reset_index(drop=True)
    D["mw_m"] = D.accession.map(m_mw); D["h_ratio"] = D.h_acc.map(lambda a: h_obs[a] / h_th[a])
    D["identity"] = Parallel(n_jobs=24, batch_size=32)(delayed(ident)(seq_h.get(a, ""), seq_m.get(b, "")) for a, b in zip(D.h_acc, D.accession))
    pe = pred[pred.dataset == name].drop_duplicates("accession").set_index("accession").pred_l2r_ens; D["pred_ens"] = D.accession.map(pe)
    o, mw = D.obs.to_numpy(float), D.mw_m.to_numpy(float)
    for lab, sel in [("all", np.ones(len(D), bool)), ("identity >= 0.90", D.identity >= 0.9), ("identity 0.70-0.90", (D.identity >= 0.7) & (D.identity < 0.9)),
                     ("identity >= 0.70", D.identity >= 0.7), ("identity < 0.70", D.identity < 0.7)]:
        sel = np.asarray(sel)
        if sel.sum() < 20: continue
        oo, mm = o[sel], mw[sel]; w0 = np.abs(oo / mm - 1) <= 0.1; wt = np.abs(oo / (mm * D.h_ratio.to_numpy()[sel]) - 1) <= 0.1
        pp = D.pred_ens.to_numpy(float)[sel]; okp = np.isfinite(pp)
        r = dict(dataset=name, subset=lab, n=int(sel.sum()), median_identity=float(D.identity[sel].median()), pct_within10_theoretical=100 * float(w0.mean()),
                 pct_within10_transfer=100 * float(wt.mean()), pct_within10_human_model=100 * float((np.abs(oo[okp] / (mm[okp] * 2 ** pp[okp]) - 1) <= 0.1).mean()) if okp.any() else np.nan)
        r["diff_transfer_vs_theor_pp"], r["ci_lo"], r["ci_hi"] = bdiff(wt, w0); mt.append(r)
    D.to_csv(OUT / ("mouse_pairs_" + name.split()[1] + ".tsv.gz"), sep="\t", index=False)
MT = pd.DataFrame(mt); MT.to_csv(OUT / "mouse_gel_shift_transfer_hcop.tsv", sep="\t", index=False)
summary.update(transfer=OT.to_dict("records"), symbol_vs_hcop=SY.to_dict("records"), coverage=CV.to_dict("records"), mouse_gel_shift=MT.to_dict("records"))
(OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(OT.drop(columns=["kappa_ci"]).round(3).to_string()); print(OT[["species", "matching", "kappa_ci"]].to_string()); print(SY.round(1).to_string()); print(CV.round(2).to_string()); print(MT.round(2).to_string())

# mass distributions of the curated orthologue pairs (counterpart of the gene-symbol subset of step 24, part D)
from scipy.spatial.distance import jensenshannon
from scipy.stats import wasserstein_distance
edges = np.arange(0, 302, 2.0)
def dens(x): h, _ = np.histogram(np.clip(x, 0, 299.99), edges); return h / h.sum()
hm_ = dict(zip(H.accession, H.mw_kda)); JS = []
for sp in ["mouse", "chicken", "cow", "fruitfly", "yeast"]:
    om_ = dict(zip(atlas(sp).accession, atlas(sp).mw_kda)); B = PAIRS[sp]
    a = np.array([hm_[x] for x in B.h_acc], float); b = np.array([om_[x] for x in B.o_acc], float)
    JS.append(dict(species=sp, n_pairs=len(B), JS_divergence_2kDa=float(jensenshannon(dens(a), dens(b), base=2) ** 2),
                   wasserstein_kDa=float(wasserstein_distance(np.clip(a, 0, 300), np.clip(b, 0, 300))), median_mw_human=float(np.median(a)), median_mw_other=float(np.median(b))))
JSD = pd.DataFrame(JS); JSD.to_csv(OUT / "orthologue_mass_divergence_hcop.tsv", sep="\t", index=False)
summary["mass_divergence"] = JSD.to_dict("records"); (OUT / "summary.json").write_text(json.dumps(summary, indent=1, default=float)); print(JSD.round(4).to_string())
