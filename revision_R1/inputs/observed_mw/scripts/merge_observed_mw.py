"""Merge per-source apparent-MW tables into observed_mw_merged.tsv.
Usage: python -I merge_observed_mw.py <observed_mw_dir>
"""
import sys
from pathlib import Path

import pandas as pd

base = Path(sys.argv[1])
der = base / "derived"
up = pd.read_csv(base / "raw" / "uniprot" / "uniprot_sprot_human_mouse_2026.tsv", sep="\t", dtype=str)
up_mass = (pd.to_numeric(up.set_index("Entry")["Mass"]) / 1000).round(2)
up_gene = up.set_index("Entry")["Gene Names (primary)"]

COLS = ["uniprot_accession", "gene_symbol", "species", "observed_mw_kda", "observed_mw_range_kda",
        "calculated_mw_kda", "ratio_observed_calculated", "n_measurements", "sample", "source",
        "source_id", "evidence", "licence", "notes"]
parts = []

# PUMBA
p = pd.read_csv(der / "pumba_apparent_mw.tsv", sep="\t")
p["acc0"] = p.accession.str.split("-").str[0]
calc = p.acc0.map(up_mass)
iso = p.accession.str.contains("-")
parts.append(pd.DataFrame({
    "uniprot_accession": p.accession,
    "gene_symbol": p.gene_symbol.fillna(p.acc0.map(up_gene)),
    "species": p.organism,
    "observed_mw_kda": p.apparent_mw_kda_median,
    "observed_mw_range_kda": p.apparent_mw_kda_min.round(1).astype(str) + "-" + p.apparent_mw_kda_max.round(1).astype(str),
    "calculated_mw_kda": calc.where(~iso & calc.notna(), p.calc_mw_kda).round(2),
    "n_measurements": p.n_runs,
    "sample": p.cell_lines,
    "source": "PUMBA (Mylonas et al. 2023 J Mol Biol 435:167933; PRIDE PXD026750)",
    "source_id": "PXD026750:" + p.accession,
    "evidence": "gel-slice LC-MS/MS (1D SDS-PAGE, ~46 slices, internal MW calibration); main peak, median over runs",
    "licence": "CC0 (PRIDE)",
    "notes": p.runs_with_secondary_peak.map(lambda n: f"secondary peak(s) in {n} run(s)" if n else ""),
}))

# ESBL mpkCCD
e = pd.read_csv(der / "esbl_mpkCCD_apparent_mw.tsv", sep="\t")
parts.append(pd.DataFrame({
    "uniprot_accession": e.uniprot_accession,
    "gene_symbol": e.gene_symbol,
    "species": "mouse",
    "observed_mw_kda": e.apparent_mw_kda_median.round(2),
    "observed_mw_range_kda": e.apparent_mw_kda_min.round(1).astype(str) + "-" + e.apparent_mw_kda_max.round(1).astype(str),
    "calculated_mw_kda": e.calc_mw_kda_refseq.round(2),
    "n_measurements": e.n_fractions,
    "sample": "mpkCCD (mouse collecting duct) cell line; differential-centrifugation fractions",
    "source": "ESBL/NHLBI MWRatios (Yang et al. 2015 Am J Physiol Cell Physiol, PMID 26310816)",
    "source_id": "RefSeqGI:" + e.refseq_gi.astype(str),
    "evidence": "gel-slice LC-MS/MS 'virtual Western' (43 SDS-PAGE slices); apparent/calculated ratio x RefSeq MW",
    "licence": "US Government work (NIH intramural), no restriction stated",
    "notes": "calculated_mw from RefSeq isoform; per-fraction: " + e.per_fraction_apparent_kda,
}))

# SWISS-2DPAGE
s = pd.read_csv(der / "swiss2dpage_apparent_mw.tsv", sep="\t")
parts.append(pd.DataFrame({
    "uniprot_accession": s.accession,
    "gene_symbol": s.gene,
    "species": s.species,
    "observed_mw_kda": s.apparent_mw_kda_median.round(2),
    "observed_mw_range_kda": s.apparent_mw_kda_min.round(1).astype(str) + "-" + s.apparent_mw_kda_max.round(1).astype(str),
    "calculated_mw_kda": s.uniprot_mass_kda.round(2),
    "n_measurements": s.n_spots,
    "sample": s.masters,
    "source": "SWISS-2DPAGE release 19.2 (SIB, 2011)",
    "source_id": "SWISS-2DPAGE:" + s.accession,
    "evidence": s.gel_types.map(lambda g: "2-D PAGE spot Mw" if g == "2D" else ("1-D SDS-PAGE band" if g == "1D" else "2-D spot + 1-D band")),
    "licence": "SIB: free for non-profit use, content not to be modified; commercial licence required",
    "notes": "multiple spots may be isoforms/fragments/PTM forms",
}))

m = pd.concat(parts, ignore_index=True)
m["ratio_observed_calculated"] = (m.observed_mw_kda / m.calculated_mw_kda).round(3)
m = m[COLS].sort_values(["species", "gene_symbol", "source"])
m.to_csv(base / "observed_mw_merged.tsv", sep="\t", index=False)
print(len(m))
print(m.groupby(["species", "source"]).agg(rows=("source", "size"),
                                           with_acc=("uniprot_accession", lambda x: x.notna().sum())))
for sp in ["human", "mouse"]:
    x = m[(m.species == sp) & m.uniprot_accession.notna()]
    print(sp, "unique accessions", x.uniprot_accession.str.split("-").str[0].nunique())
