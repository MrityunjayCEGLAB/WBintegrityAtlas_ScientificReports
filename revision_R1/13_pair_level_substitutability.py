"""Step 13: pair-level test with documented relabelling cases from public sources.

Input: inputs/public_cases/curated_pairs.tsv (99 pairs, 35 documents; every quote verified verbatim by code/13a_check_curated_pairs.py).
Each row is one documented pair: a band labelled as protein X (claimed) that the official text links to protein Y (source / other label).
evidence_class: label_corrected (true identity stated) | source_image_label (traced to a source image labelled Y) |
                cross_label_duplicate (same image labelled X and Y, direction unknown) | ambiguous_assignment (mapping not stated; excluded).
Analysis sets: PRIMARY = label_corrected + source_image_label (direction known); ALL = primary + cross_label_duplicate.
Unit: unique unordered gene pair per set (duplicates across documents are counted once); each pair carries weight 1 / (pairs from its document)
so that documents with many pairs (e.g. one ORI case) do not dominate (document-weighted statistics are reported next to the unweighted ones).
Statistics per pair: |dMW| between theoretical masses; share of proteome proteins closer in mass to X than Y; whether Y is a common marker.
Null: Y replaced by a random protein (all proteins; proteins of 20-80 kDa), 10,000 draws. Also reported without pairs involving loading
controls, to separate mass proximity from the 'loading control relabelled' pattern.
Outputs: results/13_pair_level/ (pairs_analysed.tsv, pair_level_results.tsv/.json)"""
import sys, json; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
out = RES / "13_pair_level"; out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(13)
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper(); df = df.drop_duplicates("g").reset_index(drop=True)
mw = df.mw_kda.to_numpy(float); is_m = df.is_marker.astype(str).str.lower().eq("true").to_numpy(); gidx = dict(zip(df.g, df.index))
C = pd.read_csv(REV / "inputs/public_cases/curated_pairs.tsv", sep="\t", dtype=str).fillna("")
C = C[(C.claimed_symbol_human != "") & (C.source_symbol_human != "") & (C.evidence_class != "ambiguous_assignment")].copy()
C["claimed"] = C.claimed_symbol_human.str.upper(); C["source"] = C.source_symbol_human.str.upper()
missing = sorted(set(C.claimed[~C.claimed.isin(gidx)]) | set(C.source[~C.source.isin(gidx)]))
C = C[C.claimed.isin(gidx) & C.source.isin(gidx) & (C.claimed != C.source)].copy()
C["key"] = [tuple(sorted(x)) for x in zip(C.claimed, C.source)]
rows = []
for _, r in C.iterrows():
    ia, ib = gidx[r.claimed], gidx[r.source]; d_ = abs(mw[ia] - mw[ib]); dist = np.abs(mw - mw[ia]); dist[ia] = np.inf
    rows.append(dict(pair_id=r.pair_id, case_id=r.case_id, document_id=r.document_id, evidence_class=r.evidence_class, claimed=r.claimed, source=r.source, mw_claimed=mw[ia], mw_source=mw[ib],
                     abs_delta_kda=d_, closer_proteins=int((dist < d_).sum()), rank_percentile=float((dist < d_).sum() / (len(mw) - 1)),
                     source_is_marker=bool(is_m[ib]), claimed_is_marker=bool(is_m[ia]), key=r.key, source_url=r.source_url))
A = pd.DataFrame(rows); A.drop(columns="key").to_csv(out / "pairs_analysed.tsv", sep="\t", index=False)
def wmedian(x, w):
    """Weighted median."""
    o = np.argsort(x); x, w = np.asarray(x)[o], np.asarray(w)[o]; c = np.cumsum(w) / w.sum(); return float(x[np.searchsorted(c, 0.5)])
def analyse(P, label, n=10000):
    """Observed mass differences of a pair set against n random replacements of the source protein."""
    P = P.drop_duplicates("key").reset_index(drop=True); w = 1.0 / P.document_id.map(P.document_id.value_counts()).to_numpy()
    cl = P.claimed.map(gidx).to_numpy(); obs = P.abs_delta_kda.to_numpy()
    r = dict(set=label, n_pairs=len(P), n_documents=int(P.document_id.nunique()), obs_median_abs_delta=float(np.median(obs)), obs_docweighted_median=wmedian(obs, w),
             pct_within_2kDa=100 * float((obs <= 2).mean()), pct_within_5kDa=100 * float((obs <= 5).mean()), pct_within_10kDa=100 * float((obs <= 10).mean()),
             median_rank_percentile=float(P.rank_percentile.median()), n_source_marker=int(P.source_is_marker.sum()), n_pairs_with_any_marker=int((P.source_is_marker | P.claimed_is_marker).sum()))
    for nm, pool in [("all", np.arange(len(df))), ("20_80kDa", np.where((mw >= 20) & (mw <= 80))[0])]:
        med, wmed, w5, mk = np.empty(n), np.empty(n), np.empty(n), np.empty(n)
        for k in range(n):
            src = rng.choice(pool, len(P)); d_ = np.abs(mw[cl] - mw[src]); med[k] = np.median(d_); wmed[k] = wmedian(d_, w); w5[k] = (d_ <= 5).mean(); mk[k] = is_m[src].sum()
        r[f"null_{nm}_median"] = float(med.mean()); r[f"P_{nm}_median"] = float((np.sum(med <= r["obs_median_abs_delta"]) + 1) / (n + 1))
        r[f"null_{nm}_docweighted_median"] = float(wmed.mean()); r[f"P_{nm}_docweighted_median"] = float((np.sum(wmed <= r["obs_docweighted_median"]) + 1) / (n + 1))
        r[f"null_{nm}_pct_within_5kDa"] = 100 * float(w5.mean()); r[f"P_{nm}_within_5kDa"] = float((np.sum(w5 >= (obs <= 5).mean()) + 1) / (n + 1))
        r[f"null_{nm}_source_marker_expected"] = float(mk.mean()); r[f"P_{nm}_source_marker"] = float((np.sum(mk >= r["n_source_marker"]) + 1) / (n + 1))
    return r
prim = A[A.evidence_class.isin(["label_corrected", "source_image_label"])]
noM = lambda P: P[~(P.source_is_marker | P.claimed_is_marker)]
res = [analyse(prim, "primary: direction known"), analyse(noM(prim), "primary without loading-control pairs"), analyse(A, "all non-ambiguous (incl. cross-label duplicates)"),
       analyse(noM(A), "all non-ambiguous without loading-control pairs"), analyse(A[A.evidence_class == "label_corrected"], "label_corrected only"),
       analyse(noM(A[A.evidence_class == "cross_label_duplicate"]), "cross-label duplicates without loading-control pairs")]
R = pd.DataFrame(res); R.to_csv(out / "pair_level_results.tsv", sep="\t", index=False)
(out / "pair_level_results.json").write_text(json.dumps(dict(symbols_not_in_atlas=missing, results=res), indent=1)); pd.set_option("display.width", 250)
print("symbols not in atlas:", missing); print(R.set_index("set").T.to_string())
