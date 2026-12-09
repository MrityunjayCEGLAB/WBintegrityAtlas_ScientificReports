"""Step 6b: export cell-line expression data and the claim-plausibility model for the Explorer 'Sample check' tab and wb_check_claim.py.

Source: Human Protein Atlas cell-line RNA (nTPM, 1,206 cell lines; CC BY 4.0). Mapped to the human atlas by gene symbol.
Files (docs/explorer/data/celllines/):
  meta.json  - cell-line list, per-protein HPA presence, per-gene median/MAD of log2(nTPM+1), fraction of lines < 1 nTPM, 101 quantiles (uint8, base64),
               the deployed claim model (step 19), and reference values computed in Python for testing the JavaScript code.
  L<k>.bin   - one file per cell line: uint8 per protein in data/human.json order, value = round(16 * log2(nTPM+1)) (0..255).
  X<k>.bin   - neural expected expression (step 36): uint8 per protein, round(16 * expected log2(nTPM+1)) predicted from the rest of the line's
               transcriptome by a denoising autoencoder that never saw this line (5-fold cross-validation by line); 255 = gene not modelled.
The features used in the browser are computed from these quantised values; the Python reference values below use the same functions.
"""
import sys, json, zipfile, base64; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
EXP = GH / "docs/explorer/data/celllines"; EXP.mkdir(parents=True, exist_ok=True)
H = json.loads((GH / "docs/explorer/data/human.json").read_text()); genes = [g.upper() for g in H["p"]["gene"]]; n = len(genes)
with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z: cl = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
cl["g"] = cl["Gene name"].str.upper()
M = cl.pivot_table(index="Cell line", columns="g", values="nTPM", aggfunc="max")
lines = sorted(M.index.tolist(), key=str.lower)
col = {g: j for j, g in enumerate(M.columns)}; present = np.array([g in col for g in genes]); jj = np.array([col.get(g, 0) for g in genes])
X = M.loc[lines].to_numpy(float)[:, jj]; X[:, ~present] = np.nan          # lines x proteins (atlas order)
Q = np.clip(np.round(16 * np.log2(np.nan_to_num(X, nan=0) + 1)), 0, 255).astype(np.uint8)
for k in range(len(lines)): (EXP / f"L{k}.bin").write_bytes(Q[k].tobytes())
LV = Q.astype(float) / 16                                                   # quantised log2(nTPM+1)
med = np.median(LV, axis=0); mad = np.median(np.abs(LV - med), axis=0) * 1.4826 + 1e-6; loss = (LV < 1.0).mean(axis=0)   # nTPM < 1  <=> log2(nTPM+1) < 1
PQ = np.linspace(0, 1, 101); quant = np.clip(np.round(np.quantile(LV, PQ, axis=0) * 16), 0, 255).astype(np.uint8).T   # proteins x 101
def pct_from_quant(qrow, v):
    """Fraction of lines below v, from the 101 quantiles: 0 at/below the minimum, else the largest probability whose quantile is < v,
    linearly interpolated within a strictly increasing segment (identical function in app.js)."""
    q = qrow.astype(float) / 16
    if v <= q[0]: return 0.0
    if v > q[-1]: return 1.0
    k = int(np.searchsorted(q, v, side="left"))          # q[k-1] < v <= q[k]
    if q[k] == q[k - 1]: return float(PQ[k - 1])
    return float(PQ[k - 1] + (PQ[k] - PQ[k - 1]) * (v - q[k - 1]) / (q[k] - q[k - 1]))
model = json.loads((RES / "19_claim_plausibility/claim_plausibility_model.json").read_text())
def score(i, line_k):
    """Claim-plausibility probability and feature vector for protein i in cell line line_k."""
    v = Q[line_k, i] / 16; f = [v, pct_from_quant(quant[i], v), (v - med[i]) / mad[i], loss[i]]
    z = model["intercept"] + sum(c * (x - m) / s for c, x, m, s in zip(model["coef"], f, model["mean"], model["scale"])); return 1 / (1 + np.exp(-z)), f
gidx = {g: i for i, g in enumerate(genes)}
refs = []
for g, line in [("CASP3", "MCF-7"), ("STAT3", "PC-3"), ("BAX", "JURKAT"), ("CDKN2A", "MDA-MB-231"), ("GAPDH", "HeLa"), ("TP53", "SK-OV-3"), ("PTEN", "HCC1937"), ("CDH1", "SK-BR-3")]:
    if g in gidx and line in lines:
        p, f = score(gidx[g], lines.index(line)); refs.append(dict(gene=g, line=line, line_index=lines.index(line), protein_index=gidx[g], score=float(p), features=[float(x) for x in f]))
def wecn(line_k, q, sigma=1.0, exclude=-1):
    """Expression-weighted effective candidate number at mass q in one cell line (Gaussian kernel, cut at 4 sigma)."""
    m = np.array(H["p"]["mw"], float); d = (m - q) / sigma; keep = np.abs(m - q) <= 4 * sigma; keep[exclude] = keep[exclude] and exclude < 0
    w = np.exp(-0.5 * d ** 2) * (2 ** (Q[line_k] / 16) - 1) * keep; p = w[w > 0] / w.sum(); return float(np.exp(-(p * np.log(p)).sum()))
wref = [dict(line=l, line_index=lines.index(l), q=q, ecn_weighted=wecn(lines.index(l), q)) for l, q in [("HeLa", 36.0), ("MCF-7", 31.6), ("JURKAT", 21.18)]]
# neural expected expression (step 36): label-free check that flags a claim when the observed log2 level is below expected + threshold
# (threshold set to flag 10% of reference claims)
NNdir = RES / "36_neural_expected_expression"; nn_meta = None
if (NNdir / "cache/expected_log2ntpm_cv.npz").exists():
    Zx = np.load(NNdir / "cache/expected_log2ntpm_cv.npz", allow_pickle=False); Ex, Elines, Egenes = Zx["E"], [str(x) for x in Zx["lines"]], [str(g).upper() for g in Zx["genes"]]
    el = {l: r for r, l in enumerate(Elines)}; eg = {g: c for c, g in enumerate(Egenes)}
    gcol = np.array([eg.get(g, -1) for g in genes]); modelled = (gcol >= 0) & present
    XQ = np.full((len(lines), n), 255, np.uint8)
    for k, l in enumerate(lines):
        r = el[l]; XQ[k, modelled] = np.clip(np.round(16 * np.maximum(Ex[r, gcol[modelled]], 0)), 0, 254).astype(np.uint8)
        (EXP / f"X{k}.bin").write_bytes(XQ[k].tobytes())
    nn_workload = json.loads((NNdir / "uncertainty_and_workload.json").read_text()); nn_summary = json.loads((NNdir / "summary.json").read_text())
    lf = {r["score"]: r for r in nn_summary["label_free"]}["neural residual (observed - expected)"]
    nn_refs = []
    for g, line in [("CASP3", "MCF-7"), ("STAT3", "PC-3"), ("BAX", "JURKAT"), ("TP53", "SK-OV-3"), ("PTEN", "LNCaP"), ("GAPDH", "HeLa"), ("CDH1", "SK-BR-3")]:
        if g in gidx and line in lines:
            i, k = gidx[g], lines.index(line)
            if XQ[k, i] != 255: nn_refs.append(dict(gene=g, line=line, line_index=k, protein_index=i, residual=float(Q[k, i] / 16 - XQ[k, i] / 16)))
    nn_meta = dict(threshold_residual_log2=nn_workload["workload"]["threshold_residual_log2"], n_modelled=int(modelled.sum()), cv_lines="5-fold by cell line; 5 networks averaged",
                   sensitivity_at_10pct=float(lf["sensitivity_at_10pct"]), claim_weighted_sensitivity_at_10pct=float(lf["claim_weighted_sensitivity_at_10pct"]),
                   pct_all_pairs_flagged=nn_workload["workload"]["pct_all_modelled_pairs_flagged"], reference_checks=nn_refs,
                   model="denoising autoencoder (12,000 most variable genes -> 512 -> 64 -> 512 -> 12,000), trained on all HPA cell lines without any claim or label")
b64 = lambda a: base64.b64encode(np.ascontiguousarray(a).tobytes()).decode()
meta = dict(source="Human Protein Atlas cell-line RNA consensus (nTPM), v26; CC BY 4.0", encoding="uint8 = round(16*log2(nTPM+1))", n_proteins=n, lines=lines,
            hpa_present=b64(present.astype(np.uint8)), median_log2=b64(med.astype(np.float32)), mad_log2=b64(mad.astype(np.float32)), loss_freq=b64(loss.astype(np.float32)),
            quantiles_u8=b64(quant), model=model, reference_checks=refs, weighted_ecn_checks=wref, nn_expected=nn_meta)
(EXP / "meta.json").write_text(json.dumps(meta, separators=(",", ":")))
print(len(lines), "lines;", int(present.sum()), "of", n, "proteins with HPA data; meta", round((EXP / "meta.json").stat().st_size / 1e6, 2), "MB")
for r in refs: print(r["gene"], r["line"], round(r["score"], 3), [round(x, 3) for x in r["features"]])
