"""Build per-protein observed-MW tables from ESBL (Knepper mpkCCD) and SWISS-2DPAGE.
Usage: python -I build_small_sources.py <observed_mw_dir>
Writes derived/esbl_mpkCCD_apparent_mw.tsv and derived/swiss2dpage_apparent_mw.tsv
"""
import re
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd

base = Path(sys.argv[1])
raw, der = base / "raw", base / "derived"
der.mkdir(exist_ok=True)

up = pd.read_csv(raw / "uniprot" / "uniprot_sprot_human_mouse_2026.tsv", sep="\t", dtype=str)
up["Mass"] = pd.to_numeric(up["Mass"])
up["species"] = up["Organism (ID)"].map({"9606": "human", "10090": "mouse"})
gene_map = {}
for _, r in up.iterrows():
    sp = r["species"]
    for g in [r["Gene Names (primary)"]] + str(r["Gene Names (synonym)"]).split():
        if isinstance(g, str) and g and g != "nan":
            gene_map.setdefault((sp, g.upper()), []).append((r["Entry"], r["Mass"], g == r["Gene Names (primary)"]))


def map_gene(sp, sym, mass_da=None):
    """Return (accession, uniprot_mass_da) preferring primary-name match; tie-break by mass."""
    c = gene_map.get((sp, str(sym).upper()), [])
    if not c:
        return None, None
    prim = [x for x in c if x[2]] or c
    if len(prim) > 1 and mass_da:
        prim = sorted(prim, key=lambda x: abs(x[1] - mass_da))
    return prim[0][0], prim[0][1]


# ---------------- ESBL mpkCCD (mouse) ----------------
wb = openpyxl.load_workbook(raw / "esbl_knepper_mpkCCD" / "Gene_Symbols_by_Ratio_Updated.xlsx", read_only=True)
ws = wb.worksheets[0]
fr = ["1K", "4K", "17K", "200Kp", "200Ks"]
rows = []
for i, r in enumerate(ws.iter_rows(values_only=True)):
    if i < 2 or r[0] is None:
        continue
    gi = re.search(r'"(\d+)"\)$', str(r[0]))
    sym = re.search(r',"([^"]+)"\)$', str(r[2]))
    calc = r[4]
    if not (gi and sym and isinstance(calc, (int, float))):
        continue
    ratios = {}
    for k, f in enumerate(fr):
        vals = [v for v in (r[6 + 2 * k], r[7 + 2 * k]) if isinstance(v, (int, float))]
        if vals:
            ratios[f] = float(np.mean(vals))
    if not ratios:
        continue
    app = {f: v * calc / 1000 for f, v in ratios.items()}
    rows.append({"refseq_gi": gi.group(1), "gene_symbol": sym.group(1), "calc_mw_kda_refseq": calc / 1000,
                 "n_fractions": len(app),
                 "apparent_mw_kda_median": float(np.median(list(app.values()))),
                 "apparent_mw_kda_min": min(app.values()), "apparent_mw_kda_max": max(app.values()),
                 "ratio_median": float(np.median(list(ratios.values()))),
                 "per_fraction_apparent_kda": ";".join(f"{f}={v:.1f}" for f, v in app.items()),
                 "annotation": r[17]})
es = pd.DataFrame(rows)
acc = es.apply(lambda x: map_gene("mouse", x.gene_symbol, x.calc_mw_kda_refseq * 1000), axis=1)
es["uniprot_accession"] = [a[0] for a in acc]
es["uniprot_mass_kda"] = [a[1] / 1000 if a[1] else np.nan for a in acc]
es.to_csv(der / "esbl_mpkCCD_apparent_mw_all_isoforms.tsv", sep="\t", index=False)
# one row per gene: isoform whose RefSeq calc MW is closest to UniProt canonical mass
es["_d"] = (es["calc_mw_kda_refseq"] - es["uniprot_mass_kda"]).abs()
es1 = es.sort_values(["gene_symbol", "_d"]).drop_duplicates("gene_symbol").drop(columns="_d")
es1.to_csv(der / "esbl_mpkCCD_apparent_mw.tsv", sep="\t", index=False)
print("ESBL rows", len(es), "genes", len(es1), "mapped", es1.uniprot_accession.notna().sum())

# ---------------- SWISS-2DPAGE ----------------
sp = pd.read_csv(der / "swiss2dpage_spots.tsv", sep="\t", dtype=str)
sp = sp[sp.taxid.isin(["9606", "10090"])].copy()
sp["mw_kda"] = sp.apparent_mw_da.astype(float) / 1000
upm = up.set_index("Entry")["Mass"]
g = sp.groupby(["accession", "gene", "taxid"])
s2 = g.agg(n_spots=("spot", "nunique"), apparent_mw_kda_median=("mw_kda", "median"),
           apparent_mw_kda_min=("mw_kda", "min"), apparent_mw_kda_max=("mw_kda", "max"),
           masters=("master", lambda x: ";".join(sorted(set(x)))),
           gel_types=("gel_type", lambda x: ";".join(sorted(set(x))))).reset_index()
s2["species"] = s2.taxid.map({"9606": "human", "10090": "mouse"})
s2["uniprot_mass_kda"] = s2.accession.map(upm) / 1000
s2.to_csv(der / "swiss2dpage_apparent_mw.tsv", sep="\t", index=False)
print("SWISS-2DPAGE proteins", s2.groupby("species").size().to_dict())
