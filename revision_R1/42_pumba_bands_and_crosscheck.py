"""Step 42: PUMBA per cell line, reproducible additional bands, and a cross-check against PUMBA's own merged profiles.

A. From our per-run PUMBA table (inputs/observed_mw/derived/pumba_apparent_mw_per_run.tsv.gz; PRIDE PXD026750, 15 human runs in HeLa, HEK293, HCT116,
   U2OS and K562): the apparent mass per cell line (median of its runs) and 'reproducible additional bands' = secondary peaks (>= 30% of the main peak,
   >= 4 slices away; see inputs/observed_mw/SOURCES.md) that recur within 10% in at least two runs. Such a band is a documented form of
   the protein (cleavage, processing, modification, isoform or complex) and is useful to an editor who sees a second band.
B. Cross-check: for a random sample of measured proteins (plus named examples), PUMBA's public backend (https://pumba.dcsr.unil.ch/backend, the API used by
   the authors' code at https://github.com/UNIL-PAF/pumba-datamining) returns the merged profile per cell line ('theoMergedProtein': intensities over
   theoretical-mass slices). The authors' peak detection (R/functions/peak_detection.R, thresholds from R/functions/config.R) is ported below and the
   highest peak per cell line is compared with our per-cell-line value. Backend responses are cached in inputs/pumba_backend_crosscheck/.
Outputs: results/42_pumba_bands/
"""
import sys, json, time, urllib.request; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import REV, RES
OUT = RES / "42_pumba_bands"; OUT.mkdir(parents=True, exist_ok=True)
CACHE = REV / "inputs/pumba_backend_crosscheck"; CACHE.mkdir(parents=True, exist_ok=True)
LINES = {"HCT": "HCT116", "HEK293": "HEK293", "HeLa": "HeLa", "K562": "K562", "U2OS": "U2OS"}

# A. masses per cell line and reproducible additional bands
R = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw_per_run.tsv.gz", sep="\t"); R = R[R.organism == "human"].copy()
R["line"] = R.cell_line.map(LINES).fillna(R.cell_line)
pu = pd.read_csv(REV / "inputs/observed_mw/derived/pumba_apparent_mw.tsv", sep="\t"); pu = pu[(pu.organism == "human")]
from common import load_atlas
keep = set(pu[(pu.n_runs >= 3) & (pu.log10_sd <= 0.05)].accession) & set(load_atlas("human").accession)   # reproducibly measured proteins of the human atlas (as in step 22)
rows = []
for acc, g in R[R.accession.isin(keep)].groupby("accession"):
    main = float(np.exp(np.median(np.log(g.apparent_mw_kda))))
    per_line = g.groupby("line").apparent_mw_kda.median()
    sec = []
    for run, s in zip(g.run, g.secondary_peaks_kda.fillna("").astype(str)):
        for x in s.replace(",", ";").split(";"):
            try: v = float(x)
            except ValueError: continue
            if v > 0 and abs(np.log(v / main)) > np.log(1.10): sec.append((v, run))
    bands = []
    sec.sort()
    while sec:                                                   # greedy clustering on log mass (within 10%)
        v0 = sec[0][0]; cl = [x for x in sec if abs(np.log(x[0] / v0)) <= np.log(1.10)]
        runs = {r_ for _, r_ in cl}
        if len(runs) >= 2: bands.append((float(np.exp(np.mean(np.log([x[0] for x in cl])))), len(runs)))
        sec = [x for x in sec if x not in cl]
    rows.append(dict(accession=acc, gene=g.gene_symbol.iloc[0], main_kda=round(main, 1), n_runs=g.run.nunique(), n_lines=per_line.size,
                     per_line=";".join(f"{k}:{v:.1f}" for k, v in per_line.items()), line_spread_pct=round(100 * (per_line.max() / per_line.min() - 1), 1),
                     extra_bands=";".join(f"{b:.1f}({n})" for b, n in bands), n_extra_bands=len(bands)))
B = pd.DataFrame(rows); B.to_csv(OUT / "protein_bands_per_cell_line.tsv", sep="\t", index=False)
A = dict(n_proteins=len(B), n_runs_total=int(R.run.nunique()), pct_with_reproducible_extra_band=100 * float((B.n_extra_bands > 0).mean()),
         n_with_reproducible_extra_band=int((B.n_extra_bands > 0).sum()), n_measured_in_2plus_lines=int((B.n_lines >= 2).sum()),
         median_line_spread_pct=float(B[B.n_lines >= 2].line_spread_pct.median()),                 # spread is defined only for proteins measured in two or more lines
         pct_line_spread_gt10=100 * float((B[B.n_lines >= 2].line_spread_pct > 10).mean()), pct_measured_in_all_5_lines=100 * float((B.n_lines == 5).mean()))

# B. the authors' peak detection (port of R/functions/peak_detection.R) and the cross-check
INT_T, ZERO_T, MIN_REL = 1e-08, 0.8, 0.01                       # config.R
def get_peak_indexes(ints):
    ints = np.nan_to_num(np.asarray(ints, float)); peaks = []; inc = False; passed = True; last_int = 0.0; last_peak = 0.0
    for i in range(1, len(ints)):
        if ints[i] > ints[i - 1]:
            inc = True
            if not passed and ints[i - 1] <= last_peak * ZERO_T: passed = True
        else:
            if inc:
                if ints[i - 1] > INT_T:
                    if passed: peaks.append(i - 1); last_peak = ints[i - 1]; passed = False
                    elif ints[i - 1] > last_int and peaks and ints[i - 1] > ints[peaks[-1]]: last_peak = ints[i - 1]; peaks[-1] = i - 1
                    last_int = ints[i - 1]
                inc = False
    if not peaks: return []
    pk = np.array(peaks); return pk[ints[pk] >= ints[pk].max() * MIN_REL].tolist()
rng = np.random.default_rng(42)
named = ["P04406", "P60709", "Q9UPY5", "P11279", "P00533", "P04637", "P07437", "P42574", "P27361", "P04792"]   # GAPDH ACTB SLC7A11 LAMP1 EGFR TP53 TUBB CASP3 MAPK3 HSPB1
sample = list(dict.fromkeys([a for a in named if a in keep] + rng.choice(sorted(keep), 50, replace=False).tolist()))
X = []
for acc in sample:
    f = CACHE / f"{acc}.json"
    if not f.exists():
        try:
            with urllib.request.urlopen(f"https://pumba.dcsr.unil.ch/backend/merge-protein/{acc}/organism/human", timeout=90) as r: f.write_bytes(r.read())
            time.sleep(1.0)
        except Exception as ex: print("skip", acc, ex); continue
    d = json.loads(f.read_text())
    ours = B.set_index("accession").per_line.get(acc, "")
    ol = dict((k, float(v)) for k, v in (x.split(":") for x in ours.split(";") if x)) if ours else {}
    for pm in d.get("proteinMerges", []):
        t = pm["theoMergedProtein"]; ints = np.array(t["intensities"], float); mws = 10 ** np.array(t["theoMolWeights"], float)   # the backend gives log10(kDa)
        pk = get_peak_indexes(ints)
        if not pk: continue
        hi = max(pk, key=lambda k: ints[k]); line = LINES.get(pm["sample"], pm["sample"])
        strong = [k for k in pk if ints[k] >= 0.30 * ints[hi] and abs(np.log(mws[k] / mws[hi])) > np.log(1.10)]
        X.append(dict(accession=acc, line=line, pumba_highest_peak_kda=float(mws[hi]), pumba_n_peaks=len(pk), pumba_n_strong_extra_peaks=len(strong),
                      ours_kda=ol.get(line, np.nan)))
X = pd.DataFrame(X); X.to_csv(OUT / "crosscheck_vs_pumba_backend.tsv", sep="\t", index=False)
Y = X.dropna(subset=["ours_kda"]); rel = (Y.ours_kda / Y.pumba_highest_peak_kda - 1).abs()
Cc = dict(n_proteins=int(X.accession.nunique()), n_protein_line_pairs=len(Y), median_abs_diff_pct=100 * float(rel.median()), pct_within_5pct=100 * float((rel <= 0.05).mean()),
          pct_within_10pct=100 * float((rel <= 0.10).mean()), spearman=float(Y.ours_kda.rank().corr(Y.pumba_highest_peak_kda.rank())),
          note="PUMBA backend 'theoMergedProtein' profiles, highest peak by the authors' algorithm (pumba-datamining), versus our per-cell-line median of the main peak")
S = dict(per_cell_line_and_bands=A, crosscheck=Cc); (OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
def _flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, p + k + ".")
        else: yield (p + k, v)
pd.DataFrame(list(_flat(S)), columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)   # for Additional file 6
