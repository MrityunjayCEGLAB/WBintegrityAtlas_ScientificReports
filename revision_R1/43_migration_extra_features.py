"""Step 43: low-complexity, disorder, hydrophobicity and charge features as additional inputs to the migration models.

Same target (log2 observed PUMBA mass / theoretical mass), proteins (7,648) and folds (GroupKFold by gene-symbol stem) as steps 24 and 35.
Extra features per protein (from the sequence and UniProt annotations, inputs/uniprot_features_round9/, downloaded 30 Nov 2026):
  lcr_seg       fraction of residues in low-complexity windows (12-residue windows with Shannon entropy <= 2.2 bits, a SEG-like criterion)
  lcr_uniprot   fraction of residues in UniProt 'Compositional bias' regions
  disordered    fraction in UniProt 'Disordered' regions (MobiDB-lite)
  coiled        fraction in coiled-coil regions; repeats  fraction in repeats
  kd_max        maximum Kyte-Doolittle hydropathy over 19-residue windows (membrane-like segments); frac_hydrophobic (AILMFVWC)
  ncpr          net charge per residue at neutral pH (K+R-D-E)/n; fcr  fraction of charged residues; log_len
Models compared (five-fold grouped CV): gradient boosting (17 features) against gradient boosting (17 + extra); the deployed ensemble (gradient boosting + MLP on
ESM-2 embedding + 17 features) against the same ensemble with the extra features in both members. Primary metric: share within 10% of the observed mass, with a
paired bootstrap 95% CI of the difference.
Outputs: results/43_migration_extra_features/
"""
import sys, json, re, gzip, math
from pathlib import Path
HERE = Path(__file__).parent
mig_src = open(HERE / "24_migration_classes_relative_tolerance.py").read(); mig_ns = {"__file__": str(HERE / "24_migration_classes_relative_tolerance.py")}
exec(mig_src[: mig_src.index('pred = {"ridge"')], mig_ns)
X, y, groups, P, np, pd, RES, seqs = mig_ns["X"], mig_ns["y"], mig_ns["groups"], mig_ns["P"], mig_ns["np"], mig_ns["pd"], mig_ns["RES"], mig_ns["seqs"]
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.model_selection import GroupKFold
from common import REV; out = RES / "43_migration_extra_features"; out.mkdir(parents=True, exist_ok=True)
# sequences of the 9 atlas proteins absent from the current release (step 34b)
fx = REV / "inputs/esm_missing_sequences/atlas_release_sequences_missing_from_current.fasta"
if fx.exists():
    cur = None
    for line in open(fx):
        if line.startswith(">"): cur = line.split("|")[1] if "|" in line else line[1:].split()[0]; seqs[cur] = ""
        elif cur: seqs[cur] += line.strip()
U = pd.read_csv(REV / "inputs/uniprot_features_round9/human_pe_lcr.tsv", sep="\t", dtype=str).fillna("").set_index("Entry")
KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9, F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)
def span_frac(field, n, note=None):
    if not field or n == 0: return 0.0
    cov = np.zeros(n, bool)
    for m in re.finditer(r"(?:COMPBIAS|COILED|REGION|REPEAT)\s+(\d+)\.\.(\d+);?([^;]*;?\s*/note=\"([^\"]*)\")?", field):
        if note and (m.group(4) or "") != note: continue
        a, b = int(m.group(1)) - 1, int(m.group(2)); cov[max(a, 0):min(b, n)] = True
    return float(cov.mean())
def seg_frac(s, w=12, h=2.2):
    n = len(s)
    if n < w: return 0.0
    cov = np.zeros(n, bool)
    for i in range(n - w + 1):
        win = s[i:i + w]; c = {}
        for ch in win: c[ch] = c.get(ch, 0) + 1
        H = -sum(v / w * math.log2(v / w) for v in c.values())
        if H <= h: cov[i:i + w] = True
    return float(cov.mean())
def extra(acc):
    s = seqs.get(acc, ""); n = len(s) or 1; u = U.loc[acc] if acc in U.index else None
    kdw = [sum(KD.get(c, 0) for c in s[i:i + 19]) / 19 for i in range(0, max(len(s) - 18, 1))] if len(s) >= 19 else [0.0]
    return dict(lcr_seg=seg_frac(s), lcr_uniprot=span_frac(u["Compositional bias"], n) if u is not None else 0.0,
                disordered=span_frac(u["Region"], n, "Disordered") if u is not None else 0.0, coiled=span_frac(u["Coiled coil"], n) if u is not None else 0.0,
                repeats=span_frac(u["Repeat"], n) if u is not None else 0.0, kd_max=max(kdw), frac_hydrophobic=sum(s.count(c) for c in "AILMFVWC") / n,
                ncpr=(s.count("K") + s.count("R") - s.count("D") - s.count("E")) / n, fcr=sum(s.count(c) for c in "KRDE") / n, log_len=math.log(n))
XE_ = pd.DataFrame([extra(a) for a in P.acc]); EXTRA = list(XE_.columns)
XE_.assign(accession=P.acc.values).to_csv(out / "extra_features.tsv", sep="\t", index=False)
Xp = np.hstack([X, XE_.to_numpy(float)])
EMB = RES / "34_esm2_embeddings"; Eall = np.load(EMB / "embeddings_esm2_t12_35M_human.npy").astype(np.float32); accs = (EMB / "accessions.txt").read_text().split()
if (EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").exists():
    Eall = np.vstack([Eall, np.load(EMB / "embeddings_esm2_t12_35M_atlas_extra.npy").astype(np.float32)]); accs += (EMB / "accessions_atlas_extra.txt").read_text().split()
ix = {a: i for i, a in enumerate(accs)}; Emb = Eall[[ix[a] for a in P.acc]]
obs, th = P.obs.to_numpy(), P.mw_kda.to_numpy()
folds = list(GroupKFold(5).split(X, y, groups))
def zs(a, tr): mu, sd = a[tr].mean(0), a[tr].std(0) + 1e-6; return (a - mu) / sd
def gbm(): return HistGradientBoostingRegressor(max_iter=300, learning_rate=0.05, max_leaf_nodes=31, random_state=0)
def mlp(seed): return MLPRegressor(hidden_layer_sizes=(256, 64), alpha=1e-1, learning_rate_init=1e-3, max_iter=400, early_stopping=True, validation_fraction=0.1, n_iter_no_change=20, random_state=seed)
pred = {k: np.zeros(len(y)) for k in ("gbm17", "gbm_plus", "mlp17", "mlp_plus")}
NSEED = 3          # baseline and extended network use the same seeds, so the comparison is like for like (the deployed model averages 5 seeds)
def run_fold(tr, te):
    out_ = {"gbm17": gbm().fit(X[tr], y[tr]).predict(X[te]), "gbm_plus": gbm().fit(Xp[tr], y[tr]).predict(Xp[te])}
    Ez = zs(Emb, tr); A17 = np.hstack([Ez, zs(X, tr)]); Ap = np.hstack([Ez, zs(Xp, tr)])
    out_["mlp17"] = sum(mlp(s).fit(A17[tr], y[tr]).predict(A17[te]) for s in range(NSEED)) / NSEED
    out_["mlp_plus"] = sum(mlp(s).fit(Ap[tr], y[tr]).predict(Ap[te]) for s in range(NSEED)) / NSEED
    return te, out_
from joblib import Parallel, delayed
for te, o in Parallel(n_jobs=5)(delayed(run_fold)(tr, te) for tr, te in folds):
    for k, v in o.items(): pred[k][te] = v
print("folds done", flush=True)
pred["ens17"] = (pred["gbm17"] + pred["mlp17"]) / 2; pred["ens_plus"] = (pred["gbm_plus"] + pred["mlp_plus"]) / 2
def within(p): return np.abs(obs / (th * 2 ** p) - 1) <= 0.10
rng = np.random.default_rng(43); rows = []; base = {"gbm_plus": "gbm17", "ens_plus": "ens17"}
for k, p in pred.items():
    w = within(p); r = dict(model=k, pct_within10=100 * float(w.mean()), R2=float(1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)))
    if k in base:
        w0 = within(pred[base[k]]); d = w.astype(float) - w0.astype(float); bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)]
        r.update(vs=base[k], diff_pp=100 * float(d.mean()), ci_lo=100 * float(np.percentile(bs, 2.5)), ci_hi=100 * float(np.percentile(bs, 97.5)))
    rows.append(r)
T = pd.DataFrame(rows); T.to_csv(out / "model_comparison.tsv", sep="\t", index=False); print(T.to_string())
imp = gbm().fit(Xp, y); from sklearn.inspection import permutation_importance
pi = permutation_importance(imp, Xp, y, n_repeats=5, random_state=0)
names = list(mig_ns["FEAT"]) + EXTRA
pd.DataFrame(dict(feature=names, importance=pi.importances_mean)).sort_values("importance", ascending=False).to_csv(out / "permutation_importance_gbm_plus.tsv", sep="\t", index=False)
S = dict(n=len(y), extra_features=EXTRA, n_seeds_mlp=NSEED, table=rows); (out / "summary.json").write_text(json.dumps(S, indent=1))
pd.DataFrame([(r["model"], r.get("pct_within10"), r.get("diff_pp"), r.get("ci_lo"), r.get("ci_hi")) for r in rows], columns=["model", "pct_within10", "diff_pp_vs_base", "ci95_lo", "ci95_hi"]).to_csv(out / "summary_flat.tsv", sep="\t", index=False)
