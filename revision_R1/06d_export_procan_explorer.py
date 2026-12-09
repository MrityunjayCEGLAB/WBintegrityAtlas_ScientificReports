"""Step 6d: protein-level (ProCan) sample check for the Explorer.

Makes the ProCan check of step 30 (also available as wb_check_claim.py --procan) usable in the browser by writing
docs/explorer/data/procan.json for the Explorer's Sample check tab:
  lines      ProCan cell-line names (normalised: upper case, letters and digits only; as in wb_check_claim.py)
  hpa_to_row {index of the HPA cell line in celllines/meta.json: ProCan row} for HPA lines whose normalised name matches a ProCan line
  cols       atlas protein index (human.json order) of each ProCan protein column
  bits       base64 of the row-major bit matrix (rows = ProCan lines, columns = cols; 1 = quantified in the line and not in the lowest
             10% of that protein's intensities across lines; 0 = not quantified or in the lowest 10%), as in step 30
Source: ProCan-DepMapSanger (Goncalves et al. 2022 Cancer Cell 40:835; figshare 10.6084/m9.figshare.19345397; CC BY 4.0)."""
import sys, json, gzip, re, base64; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np
from pathlib import Path
from common import RES, GH, REV

ex = GH / "docs/explorer/data"
meta = json.loads((ex / "celllines/meta.json").read_text())
hum = json.loads((ex / "human.json").read_text())["p"]
acc_index = {a.split("-")[0]: i for i, a in enumerate(hum["acc"])}
with gzip.open(RES / "30_procan_sample_check/procan_detected_matrix.tsv.gz", "rt") as fh:
    hdr = fh.readline().rstrip("\n").split("\t")[1:]
    names, rows = [], []
    for line in fh:
        f = line.rstrip("\n").split("\t"); names.append(f[0]); rows.append([c == "1" for c in f[1:]])
M = np.array(rows, dtype=bool)
keep = [j for j, a in enumerate(hdr) if a in acc_index]
M = M[:, keep]; cols = [acc_index[hdr[j]] for j in keep]
R = lambda S, e: [r for r in S["results"] if r["evidence"] == e][0]
norm = lambda s: re.sub(r"[^A-Z0-9]", "", s.upper())
row_of = {n: r for r, n in enumerate(names)}
import pandas as pd                                            # cell lines matched through Cellosaurus (step 30 line map), not only by name
LM = pd.read_csv(RES / "30_procan_sample_check/procan_line_map.tsv", sep="\t").query("source == 'HPA'").dropna(subset=["procan_row"])
map_of = dict(zip(LM.cell_line, LM.procan_row))
_mp = pd.read_csv(REV / "inputs/literature/goncalves2022_procan/ProCan-DepMapSanger_mapping_file_averaged.txt", sep="\t")
label_of = {}
for c in _mp.Cell_line: label_of.setdefault(norm(c), c)                  # ProCan's own spelling of each line, for display
hpa_to_row = {str(k): row_of[map_of[l]] for k, l in enumerate(meta["lines"]) if map_of.get(l) in row_of}
packed = np.packbits(M, axis=1, bitorder="little")            # each row padded to whole bytes
out = {"source": "ProCan-DepMapSanger (Goncalves et al. 2022, Cancer Cell 40:835; CC BY 4.0), 949 cancer cell lines (947 after merging duplicate names), DIA mass spectrometry",
       "rule": "1 = quantified in the line and not in the lowest 10% of the protein's intensities across lines; 0 = not quantified or lowest 10%",
       "n_lines": len(names), "n_cols": len(cols), "row_bytes": int(packed.shape[1]),
       "check": (lambda S: {"n_claims": S["claims_compared"], "sens": R(S, "protein")["sensitivity_on_compared_claims"], "ref": R(S, "protein")["reference_flag_rate"],
                            "sens_rna": R(S, "rna")["sensitivity_on_compared_claims"], "ref_rna": R(S, "rna")["reference_flag_rate"]})(
           json.loads((RES / "30_procan_sample_check/summary.json").read_text())),
       "lines": names, "labels": [label_of.get(n, n) for n in names], "hpa_to_row": hpa_to_row, "cols": cols, "bits": base64.b64encode(packed.tobytes()).decode()}
(ex / "procan.json").write_text(json.dumps(out, separators=(",", ":")))
print(f"ProCan lines {len(names)}, proteins {len(cols)} (of {len(hdr)} in the matrix), HPA lines matched {len(hpa_to_row)} of {len(meta['lines'])};",
      f"size {(ex / 'procan.json').stat().st_size / 1e6:.1f} MB")
