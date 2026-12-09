#!/usr/bin/env python3
"""Rank candidate source proteins for a claimed western-blot protein (exploratory model, fitted in revision_R1/16_source_ranking_model.py).
Given a claimed human gene symbol, list the proteins most likely to be the real origin of a band that was relabelled as the claimed protein,
using a logistic model fitted on publicly documented relabelling pairs (ORI findings, journal correction/retraction notices).
Leave-one-document-out validation (38 curated direction-known pairs, 16 documents): the true source ranked in the top 1% of ~20,000 proteins for 53% of pairs and the top 5% for 79% (random 1% / 5%).
The strongest feature is research attention (number of PubMed articles linked to the gene, NCBI gene2pubmed): sources of relabelled bands are usually well-studied proteins.
A prioritisation aid with a small training set; not evidence of misconduct.
Usage (from the repository root):  python outdated/wb_rank_sources.py GAPDH --top 20  [--model-dir revision_R1/results/16_source_ranking]"""
import argparse, json, math, sys
from pathlib import Path
import pandas as pd, numpy as np
ap = argparse.ArgumentParser(); ap.add_argument("gene"); ap.add_argument("--top", type=int, default=20); ap.add_argument("--model-dir", default=str(Path(__file__).resolve().parent.parent / "revision_R1/results/16_source_ranking")); ap.add_argument("--mw", type=float, default=None, help="override claimed mass (kDa), e.g. apparent mass"); a = ap.parse_args()
md = Path(a.model_dir); M = json.load(open(md / "source_ranking_model.json")); G = pd.read_csv(md / "gene_features_human.tsv", sep="\t")
g = G[G.gene == a.gene.upper()]
if g.empty and a.mw is None: sys.exit(f"gene {a.gene} not in table; give --mw")
q = a.mw if a.mw is not None else float(g.mw_kda.iloc[0]); pref = "".join(c for c in a.gene.upper() if c.isalpha())[:0]
import re; pref = re.match(r"[A-Z]+", a.gene.upper()).group(0) if re.match(r"[A-Z]+", a.gene.upper()) else ""
C = G[G.gene != a.gene.upper()].copy(); d = (C.mw_kda - q).abs()
cols = [np.log(d + 0.1), (d <= 2).astype(float), C.is_marker, C.log_expression, C.is_signalling, C.is_family, C.ecn_percentile, C.gene.str.extract(r"^([A-Z]+)")[0].fillna("").eq(pref).astype(float)]
if len(M["features"]) == 9: cols.append(C.log_publications)   # nine-feature model: adds research attention (NCBI gene2pubmed)
X = np.column_stack(cols)
C["score"] = ((X - np.array(M["mean"])) / np.array(M["scale"])) @ np.array(M["coef"]) + M["intercept"]; C["delta_kda"] = C.mw_kda - q
C = C.sort_values("score", ascending=False).head(a.top)
print(f"Claimed: {a.gene.upper()} at {q:.2f} kDa. Top {a.top} candidate source proteins (exploratory; prioritisation aid only):")
print(C[["gene", "protein_name", "mw_kda", "delta_kda", "is_marker", "score"]].round(2).to_string(index=False))
