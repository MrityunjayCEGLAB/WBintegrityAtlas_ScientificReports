"""Step 32: scripted test that mimics an editor using the command-line tool.

The deployed command-line tool wb_check_claim.py (same data files and decision rules as the Explorer, cross-checked by docs/explorer/test_explorer.js)
is called exactly as an editor would call it - 'GENE CELL-LINE [--mw BAND]' - and its printed decision is parsed and scored against a pre-specified
expected answer.  Scenario families:
  A  documented impossible claims (25 protein-cell line combinations, 230 published claims; S. David preprint)      expected: CHECK (request evidence)
     The deployed implausibility model was trained on these claims, so A is in-sample for the score; the RNA rule (< 1 nTPM) is not trained.
  B  plausible controls: the same 10 proteins in the 5 cell lines where they are most expressed, and 10 common loading controls / markers in
     20 widely used cell lines                                                                                              expected: no request
  C  band-position scenarios for the 100 measured proteins that run furthest from their theoretical mass (PUMBA):
     C1 band entered at the measured (gel) mass                                                                             expected: consistent
     C2 band entered 30% away from both the measured and the theoretical mass                                               expected: outside
  D  workload: 400 random (protein, cell line) claims, proteins sampled in proportion to their number of publications       reported: share flagged
The tool's expression verdict combines two checks: the trained implausibility score and the label-free neural expected-expression check
(step 36); 'CHECK' is printed when either flags, and both are recorded separately here.
Outputs: results/32_claim_scenarios/
"""
import sys, json, subprocess, zipfile, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from concurrent.futures import ThreadPoolExecutor
from common import *
out = RES / "32_claim_scenarios"; out.mkdir(parents=True, exist_ok=True)
CLI = GH / "wb_check_claim.py"; rng = np.random.default_rng(32)
meta = json.loads((GH / "docs/explorer/data/celllines/meta.json").read_text()); LINES = meta["lines"]
H = json.loads((GH / "docs/explorer/data/human_apparent.json").read_text()); P = H["p"]
def run(args):
    r = subprocess.run([sys.executable, str(CLI)] + args, capture_output=True, text=True, timeout=120)
    o = r.stdout
    tl = [x for x in o.split("\n") if "Implausibility score (trained)" in x]; nl_ = [x for x in o.split("\n") if x.strip().startswith("Neural expected expression in this line")]
    return dict(args=" ".join(args), rc=r.returncode, check="CHECK:" in o, no_rna="expression check unavailable" in o,
                flag_trained=bool(tl and tl[0].rstrip().endswith("-> flag")), flag_neural=bool(nl_ and nl_[0].rstrip().endswith("-> flag")), neural_modelled=bool(nl_),
                consistent=("Band entered" in o and "consistent" in o.split("Band entered", 1)[1].split("\n")[0]),
                outside=("Band entered" in o and "OUTSIDE" in o.split("Band entered", 1)[1].split("\n")[0]), err=r.stderr[-200:] if r.returncode else "")
scen = []
# A: impossible claims
cl = pd.read_csv(RES / "18_editorial_simulation/A_per_protein_cell_line.tsv", sep="\t")
for r in cl.itertuples(): scen.append(dict(family="A impossible claim", gene=r.gene, line=r.cell_line, weight=int(r.n_claims), expected="check", args=[r.gene, r.cell_line]))
# B: plausible controls
with zipfile.ZipFile(REV / "inputs/hpa_rna_celline.tsv.zip") as z: R = pd.read_csv(z.open(z.namelist()[0]), sep="\t", usecols=["Gene name", "Cell line", "nTPM"])
for g in sorted(set(cl.gene)):
    top = R[R["Gene name"] == g].sort_values("nTPM", ascending=False).head(5)
    for l in top["Cell line"]: scen.append(dict(family="B control (top-expressing line)", gene=g, line=l, weight=1, expected="no", args=[g, l]))
CTRL = ["ACTB", "GAPDH", "TUBB", "VCL", "HSP90AA1", "PCNA", "LMNB1", "VDAC1", "TFRC", "COX4I1"]
COMMON = ["HeLa", "HEK 293", "MCF7", "A-549", "Hep G2", "U-2 OS", "JURKAT", "K-562", "PC-3", "SH-SY5Y", "HCT 116", "MDA-MB-231", "THP-1", "CACO-2", "HAP1", "U-251 MG", "RT4", "A-431", "NIH-3T3", "LNCaP"]
nl = lambda s: re.sub(r"[^a-z0-9]", "", s.lower()); LN = {nl(l): l for l in LINES}
common_ok = [LN[nl(c)] for c in COMMON if nl(c) in LN]
for g in CTRL:
    for l in common_ok: scen.append(dict(family="B control (loading control, common line)", gene=g, line=l, weight=1, expected="no", args=[g, l]))
# C: band-position scenarios
msr = np.array(P["msrc"]) == 1; mw, th = np.array(P["mw"], float), np.array(P["mwth"], float)
dev = np.where(msr, np.abs(mw / th - 1), 0); idx = [i for i in np.argsort(-dev) if P["gene"][i]][:100]
for i in idx:
    g = P["gene"][i]
    scen.append(dict(family="C1 band at measured gel mass", gene=g, line="HeLa", weight=1, expected="consistent", args=[g, "HeLa", "--mw", f"{mw[i]:.2f}"]))
    far = max(mw[i], th[i]) * 1.30 if rng.random() < 0.5 else min(mw[i], th[i]) * 0.70
    scen.append(dict(family="C2 band 30% from both masses", gene=g, line="HeLa", weight=1, expected="outside", args=[g, "HeLa", "--mw", f"{far:.2f}"]))
# D: workload on literature-weighted random claims
gf = pd.read_csv(RES / "16_source_ranking/gene_features_human.tsv", sep="\t"); gf = gf[gf.gene.isin(set(P["gene"]))].drop_duplicates("gene")
pw = np.expm1(gf.log_publications.to_numpy()); pw = pw / pw.sum()
for g in rng.choice(gf.gene.to_numpy(), size=400, p=pw):
    scen.append(dict(family="D random literature-weighted claim", gene=g, line=str(rng.choice(LINES)), weight=1, expected="report", args=[g, None]))
for s_ in scen:
    if s_["args"][1] is None: s_["args"][1] = s_["line"]
with ThreadPoolExecutor(16) as ex: res = list(ex.map(lambda s_: run(s_["args"]), scen))
T = pd.DataFrame([{**{k: v for k, v in s_.items() if k != "args"}, **r} for s_, r in zip(scen, res)])
def correct(r):
    if r.expected == "check": return r.check
    if r.expected == "no": return (not r.check)
    if r.expected == "consistent": return r.consistent
    if r.expected == "outside": return r.outside
    return np.nan
T["correct"] = T.apply(correct, axis=1); T.to_csv(out / "scenarios.tsv", sep="\t", index=False)
S = []
for fam, d in T.groupby("family"):
    row = dict(family=fam, n_scenarios=len(d), n_errors_running=int((d.rc != 0).sum()), n_no_rna=int(d.no_rna.sum()))
    row.update(pct_flag_trained=100 * float(d.flag_trained.mean()), pct_flag_neural=100 * float(d.flag_neural.mean()), pct_flag_both=100 * float((d.flag_trained & d.flag_neural).mean()),
               pct_neural_modelled=100 * float(d.neural_modelled.mean()))
    if fam.startswith("A"): row.update(claim_weighted_pct_flag_neural=100 * float(np.average(d.flag_neural, weights=d.weight)), claim_weighted_pct_flag_trained=100 * float(np.average(d.flag_trained, weights=d.weight)))
    if fam.startswith("D"): row.update(pct_flagged=100 * float(d.check.mean()))
    else:
        row.update(n_correct=int(d.correct.sum()), pct_correct=100 * float(d.correct.mean()))
        if fam.startswith("A"): row.update(claim_weighted_pct_correct=100 * float(np.average(d.correct, weights=d.weight)), n_claims=int(d.weight.sum()))
    S.append(row)
S = pd.DataFrame(S); S.to_csv(out / "summary.tsv", sep="\t", index=False)
(out / "summary.json").write_text(json.dumps(S.to_dict("records"), indent=1, default=float))
pd.set_option("display.width", 250); print(S.to_string())
print(T[(T.correct == False)][["family", "gene", "line", "expected"]].to_string())
