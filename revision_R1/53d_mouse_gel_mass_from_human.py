"""Step 53d: gel (apparent) masses for mouse proteins that PUMBA did not measure, transferred from the human orthologue.

For a mouse protein with a human orthologue (curated HCOP orthologue, step 67), the predicted mouse gel mass is the mouse theoretical mass x the human gel/theoretical ratio (measured in PUMBA where available,
otherwise the human migration model's prediction). Tested on the 6,607 mouse proteins that PUMBA measured in NIH3T3 cells (results/53_other_species_resources/
mouse_transfer_check.json). Written to docs/explorer/data/mouse.json and mouse_swissprot.json as pa/palo/pahi (0 where not available) with pa_note and
pa_how; measured mouse proteins keep their PUMBA mass ('obs'). Only mouse: the transfer was tested there; cow, chicken, fruit fly and yeast have no measured
gel masses to test it against."""
import json, pathlib
import numpy as np
import sys; sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from common import GH, REV   # repository and working folders (set in common.py)
ex = GH / "docs/explorer/data"
H = json.loads((ex / "human_apparent.json").read_text())["p"]
hr = {}
for g, mw, th, src, lo, hi in zip(H["gene"], H["mw"], H["mwth"], H["msrc"], H["palo"], H["pahi"]):
    if g and g.upper() not in hr:
        if src == 1: hr[g.upper()] = (mw / th, 0.9 * mw / th, 1.1 * mw / th, 1)                     # measured human ratio; range +/-10% (covers 96% in the mouse test)
        elif lo and hi: hr[g.upper()] = (mw / th, lo / th, hi / th, 2)                                # predicted human ratio with its 80% range
# human partner of each mouse gene: its curated HCOP orthologue (step 67: >= 3 resources, reciprocal one-to-one), not the identical symbol
import gzip, csv
O2H = {}
with gzip.open(REV / "results/67_orthology/pairs_mouse.tsv.gz", "rt") as fh:
    for r in csv.DictReader(fh, delimiter="\t"): O2H[r["species_symbol"].upper()] = r["human_symbol"].upper()
hr = {m: hr[h] for m, h in O2H.items() if h in hr}
M = json.loads((ex / "mouse.json").read_text())["p"]
# check against the mouse proteins measured by PUMBA: transferred versus theoretical mass, within 10%
chk = {1: [], 2: []}; chk_th = {1: [], 2: []}
for g, mw, ob in zip(M["gene"], M["mw"], M["obs"]):
    if ob > 0 and g and g.upper() in hr:
        r, _, _, s = hr[g.upper()]; chk[s].append(abs(mw * r / ob - 1) <= 0.10); chk_th[s].append(abs(mw / ob - 1) <= 0.10)
CHK = {("from measured human ratio" if s == 1 else "from predicted human ratio"): dict(n=len(chk[s]), pct_within10_transfer=round(100 * float(np.mean(chk[s])), 1),
       pct_within10_theoretical=round(100 * float(np.mean(chk_th[s])), 1)) for s in (1, 2)}
out = REV / "results/53_other_species_resources"; (out / "mouse_transfer_check.json").write_text(json.dumps(CHK, indent=1)); print(CHK)
NOTE = (f"Predicted gel mass (mouse): mouse theoretical mass x the gel/theoretical ratio of the human orthologue (curated HCOP orthologue); the human ratio is measured (PUMBA) where "
        f"available, otherwise predicted by the human migration model. Tested on the mouse proteins measured by PUMBA (NIH3T3): within 10% of the measured mass for "
        f"{CHK['from measured human ratio']['pct_within10_transfer']:.0f}% when the human ratio was measured (theoretical mass {CHK['from measured human ratio']['pct_within10_theoretical']:.0f}%) and "
        f"{CHK['from predicted human ratio']['pct_within10_transfer']:.0f}% when it was predicted (theoretical {CHK['from predicted human ratio']['pct_within10_theoretical']:.0f}%); human and mouse PUMBA "
        "share one pipeline, so part of the agreement reflects the method. Range: +/-10% for a measured human ratio, the human 80% prediction range otherwise. A prediction, not a measurement.")
for fn in ("mouse.json", "mouse_swissprot.json"):
    f = ex / fn; d = json.loads(f.read_text()); p = d["p"]; pa, lo, hi = [], [], []
    for g, mw, ob in zip(p["gene"], p["mw"], p["obs"]):
        t = hr.get((g or "").upper())
        if t and not ob > 0: pa.append(round(mw * t[0], 2)); lo.append(round(mw * t[1], 2)); hi.append(round(mw * t[2], 2))
        else: pa.append(0); lo.append(0); hi.append(0)
    p["pa"], p["palo"], p["pahi"] = pa, lo, hi; d["pa_note"] = NOTE; d["pa_how"] = "by transfer from the human orthologue's gel/theoretical ratio"
    f.write_text(json.dumps(d, separators=(",", ":"))); print(fn, "predicted gel mass for", sum(1 for x in pa if x), "of", len(pa), "proteins")
# keep the byte sizes in index.json in step with the files
fi = ex / "index.json"; idx = json.loads(fi.read_text())
for e in idx:
    if e["key"] in ("mouse", "mouse_swissprot"): e["bytes"] = len((GH / e["file"].replace("data/", "docs/explorer/data/")).read_text())
fi.write_text(json.dumps(idx, indent=1)); print("index.json sizes updated")
