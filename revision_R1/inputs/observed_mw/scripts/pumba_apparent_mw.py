"""Compute per-protein apparent SDS-PAGE MW from PUMBA (PXD026750) MaxQuant proteinGroups.

Calibration: PUMBA backend /dataset JSON gives per-run cubic fit
log10(MW_kDa) = c0 + c1*s + c2*s^2 + c3*s^3, s = gel slice number (1 = top of gel).
For each protein group and run: profile = 'Intensity <run>-<slice>' (L+H SILAC sum),
peak slice = argmax; refined peak = intensity-weighted mean slice over peak +/-1;
apparent MW = 10**poly(refined slice). Secondary peak flagged if another local max
>= 30% of the main peak lies >= 4 slices away.

Usage: python -I pumba_apparent_mw.py <raw_pumba_dir> <out_dir>
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

raw, out = Path(sys.argv[1]), Path(sys.argv[2])
cal = {d["name"]: d for d in json.load(open(raw / "pumba_backend_dataset.json"))}

per_run = []
for pg in sorted(raw.glob("*_proteinGroups.txt")):
    cell_file = pg.name.replace("_proteinGroups.txt", "")
    df = pd.read_csv(pg, sep="\t", dtype=str, low_memory=False)
    for col in ["Reverse", "Potential contaminant", "Only identified by site"]:
        if col in df:
            df = df[df[col].fillna("") != "+"]
    runs = sorted({m.group(1) for c in df.columns if (m := re.match(r"Intensity (\d+)[-_](\d+)$", c))})
    for run in runs:
        if run not in cal:
            print("no calibration for run", run, cell_file)
            continue
        c = cal[run]["massFitResult"]["massFitCoeffs"]
        sample, organism = cal[run]["sample"], cal[run]["organism"]
        scols = sorted([(int(m.group(1)), col) for col in df.columns
                        if (m := re.match(rf"Intensity {run}[-_](\d+)$", col))])
        slices = np.array([s for s, _ in scols], dtype=float)
        X = df[[col for _, col in scols]].astype(float).fillna(0).to_numpy()
        tot = X.sum(1)
        keep = tot > 0
        Xk = X[keep]
        sub = df.loc[keep, ["Majority protein IDs", "Gene names", "Mol. weight [kDa]"]].reset_index(drop=True)
        pk = Xk.argmax(1)
        ref, nsl, second = [], [], []
        for i in range(len(Xk)):
            p = pk[i]
            lo, hi = max(0, p - 1), min(len(slices), p + 2)
            w = Xk[i, lo:hi]
            ref.append(float((w * slices[lo:hi]).sum() / w.sum()))
            nsl.append(int((Xk[i] > 0).sum()))
            prof = Xk[i]
            locmax = [j for j in range(len(prof))
                      if prof[j] > 0 and prof[j] >= (prof[j - 1] if j > 0 else 0)
                      and prof[j] >= (prof[j + 1] if j + 1 < len(prof) else 0)]
            sec = [j for j in locmax if abs(j - p) >= 4 and prof[j] >= 0.3 * prof[p]]
            second.append(";".join(f"{10 ** np.polyval(c[::-1], slices[j]):.1f}" for j in sec))
        ref = np.array(ref)
        mw = 10 ** np.polyval(np.array(c[::-1]), ref)
        r = pd.DataFrame({"run": run, "cell_line": sample, "organism": organism,
                          "protein_ids": sub["Majority protein IDs"], "gene_names": sub["Gene names"],
                          "calc_mw_kda_maxquant": sub["Mol. weight [kDa]"].astype(float),
                          "peak_slice": ref.round(2), "apparent_mw_kda": mw.round(2),
                          "n_slices_detected": nsl, "secondary_peaks_kda": second,
                          "total_intensity": tot[keep]})
        per_run.append(r)
        print(cell_file, run, sample, len(r), flush=True)

pr = pd.concat(per_run, ignore_index=True)
pr["accession"] = pr.protein_ids.str.split(";").str[0]
pr["gene_symbol"] = pr.gene_names.fillna("").str.split(";").str[0]
pr.to_csv(out / "pumba_apparent_mw_per_run.tsv.gz", sep="\t", index=False)


def agg(g):
    v = g.apparent_mw_kda.to_numpy()
    w = np.log10(v)
    return pd.Series({
        "gene_symbol": g.gene_symbol.iloc[0],
        "calc_mw_kda": g.calc_mw_kda_maxquant.iloc[0],
        "apparent_mw_kda_median": round(float(10 ** np.median(w)), 2),
        "apparent_mw_kda_min": round(float(v.min()), 2),
        "apparent_mw_kda_max": round(float(v.max()), 2),
        "log10_sd": round(float(w.std(ddof=0)), 4),
        "n_runs": len(v),
        "cell_lines": ";".join(sorted(set(g.cell_line))),
        "runs_with_secondary_peak": int((g.secondary_peaks_kda != "").sum()),
    })


summ = pr.groupby(["organism", "accession"])[[c for c in pr.columns if c not in ("organism", "accession")]].apply(agg).reset_index()
summ["ratio_apparent_calc"] = (summ.apparent_mw_kda_median / summ.calc_mw_kda).round(3)
summ.to_csv(out / "pumba_apparent_mw.tsv", sep="\t", index=False)
print(summ.groupby("organism").size())
