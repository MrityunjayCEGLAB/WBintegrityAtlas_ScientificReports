"""Step 41: antibody availability and the antibody-weighted candidate pool.

If a 2-kDa bin holds 300 proteins of which only 2 have antibodies, a blot claimed for one of the other 298 is questionable, and more so when one of
the 2 is a common marker. A relabelled band must come from a blot that was actually made, i.e. from a protein for which an antibody was at hand. The realistic pool of sources
for a band at mass q is therefore not all proteins near q but those with antibodies, and among them the common loading/compartment markers whose antibodies
are in almost every laboratory. Conversely, a western blot claimed for a protein with no catalogued antibody needs the antibody to be identified.

Data: UniProt cross-references to Antibodypedia ("N antibodies from M providers"), CPTC and ABCD for the human reference proteome (UniProt REST,
downloaded 30 Nov 2026, inputs/antibody_availability/); Human Protein Atlas western-blot verification (inputs/antibody_groundtruth/).
Outputs (results/41_antibody_availability/): per-protein table, per-bin table, window summary, tests on documented relabelling pairs, summary.json.
Weighted candidate distribution (manuscript Eq. 16): p_j(q | w) = w_j K_j(q) / sum_k w_k K_k(q), with w_j = 1[A_j >= 1] (A_j = commercial antibodies);
marker share mu(q) = sum over markers of p_j(q | w)."""
import sys, json, re; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
import numpy as np, pandas as pd
from common import load_atlas, bin_table, score, classify, REV, RES
OUT = RES / "41_antibody_availability"; OUT.mkdir(parents=True, exist_ok=True)
INP = REV / "inputs"
rng = np.random.default_rng(41)

# antibody counts per accession
J = json.load(open(INP / "antibody_availability/uniprot_human_antibody_xrefs.json"))["results"]
rows = []
for e in J:
    ab = prov = cptc = abcd = 0
    for x in e.get("uniProtKBCrossReferences", []):
        v = " ".join(p.get("value", "") for p in x.get("properties", []))
        if x["database"] == "Antibodypedia":
            m = re.match(r"(\d+) antibod\w* from (\d+) provider", v)
            if m: ab, prov = max(ab, int(m[1])), max(prov, int(m[2]))
        elif x["database"] == "CPTC": cptc = 1
        elif x["database"] == "ABCD": abcd = 1
    g = (e.get("genes") or [{}])[0].get("geneName", {}).get("value", "") if e.get("genes") else ""
    rows.append(dict(accession=e["primaryAccession"], gene_uniprot=g, antibodies=ab, providers=prov, cptc=cptc, abcd=abcd))
U = pd.DataFrame(rows).drop_duplicates("accession")
df = load_atlas("human"); df["g"] = df.gene_primary.fillna("").str.upper()
df = df.merge(U[["accession", "antibodies", "providers", "cptc", "abcd"]], on="accession", how="left")
# accessions absent from the current release, and canonical entries without an Antibodypedia cross-reference: fall back to the largest count among UniProt
# entries with the same gene symbol (e.g. TGFB1, whose canonical entry carries no cross-reference while another entry of the gene carries 1,886)
byg = U.assign(G=U.gene_uniprot.str.upper()).sort_values("antibodies", ascending=False).drop_duplicates("G").set_index("G")
miss = df.antibodies.isna() | df.antibodies.eq(0)
df["antibody_count_source"] = np.where(miss, "gene-symbol fallback", "canonical accession")
for c in ("antibodies", "providers", "cptc", "abcd"): df.loc[miss, c] = df.loc[miss, "g"].map(byg[c]).where(lambda x: x.notna(), df.loc[miss, c])
df.loc[miss & df.antibodies.fillna(0).eq(0), "antibody_count_source"] = "no Antibodypedia cross-reference"
for c in ("antibodies", "providers", "cptc", "abcd"): df[c] = df[c].fillna(0).astype(int)
H = pd.read_csv(INP / "antibody_groundtruth/wb_validated_antibody_targets.tsv", sep="\t")
H = H[H.species == "human"].drop_duplicates("uniprot_accession").set_index("uniprot_accession")
df["hpa_wb_tested"] = df.accession.map(H.n_antibodies_wb_tested).fillna(0).astype(int)
df["hpa_wb_supported"] = df.accession.map(H.n_antibodies_with_WB).fillna(0).astype(int)
df["has_ab"] = df.antibodies >= 1
WIDE = 100                                                       # 'widely available': at least 100 catalogued antibodies
df["wide_ab"] = df.antibodies >= WIDE
df["is_marker_b"] = df.is_marker.astype(str).str.lower().eq("true")
Acnt = df.antibodies.to_numpy(float); mw = df.mw_kda.to_numpy(float); hasab = df.has_ab.to_numpy(); mk = df.is_marker_b.to_numpy(); wide = df.wide_ab.to_numpy()
df[["accession", "gene_primary", "mw_kda", "audit_priority", "is_marker_b", "antibodies", "antibody_count_source", "providers", "cptc", "abcd", "hpa_wb_tested", "hpa_wb_supported", "has_ab", "wide_ab"]].to_csv(
    OUT / "protein_antibody_availability.tsv", sep="\t", index=False)

# per bin (2 kDa, as in the atlas)
t, _ = bin_table(df); t["score"] = score(t); t["prio"] = classify(t.score)
b = np.floor(mw / 2.0).astype(int)
agg = pd.DataFrame(dict(bin=b, ab=hasab, wide=wide, mk=mk, mkab=mk & hasab)).groupby("bin").agg(N=("ab", "size"), N_ab=("ab", "sum"), N_wide=("wide", "sum"), markers=("mk", "sum"), markers_with_ab=("mkab", "sum")).reset_index()
agg["start"] = agg.bin * 2.0; agg["pct_ab"] = 100 * agg.N_ab / agg.N; agg["pct_wide"] = 100 * agg.N_wide / agg.N
agg = agg.merge(t[["start", "prio"]], on="start", how="left")
agg.to_csv(OUT / "bins_antibody_availability.tsv", sep="\t", index=False)

# per protein: window and weighted candidate pool at its own mass
def pool(q, w=None, sigma_rel=None, window=0.10):
    inw = np.abs(mw - q) <= window * q
    K = np.exp(-(mw - q) ** 2 / 2.0) if sigma_rel is None else np.exp(-(np.log(mw) - np.log(q)) ** 2 / (2 * sigma_rel ** 2))
    return inw, K
rec = []
for i in range(len(df)):
    q = mw[i]; inw, K = pool(q); inw[i] = False; K = K.copy(); K[i] = 0.0
    wK = K * hasab; s_all = K.sum(); s_ab = wK.sum(); cK = K * Acnt; s_c = cK.sum(); p_c = cK / s_c if s_c > 0 else cK
    p_ab = wK / s_ab if s_ab > 0 else wK
    ecn_all = np.exp(-(lambda p: (p[p > 0] * np.log(p[p > 0])).sum())(K / s_all)) if s_all > 0 else 0
    ecn_ab = np.exp(-(lambda p: (p[p > 0] * np.log(p[p > 0])).sum())(p_ab)) if s_ab > 0 else 0
    rec.append(dict(n_window=int(inw.sum()), n_window_ab=int((inw & hasab).sum()), n_window_wide=int((inw & wide).sum()), n_window_marker_ab=int((inw & hasab & mk).sum()),
                    markers_window=";".join(df.gene_primary.fillna("?").to_numpy()[inw & hasab & mk][:8]), ecn_all=ecn_all, ecn_ab=ecn_ab, marker_share_ab=float(p_ab[mk].sum()) if s_ab > 0 else 0.0,
                    ecn_antibody_weighted=float(np.exp(-(p_c[p_c > 0] * np.log(p_c[p_c > 0])).sum())) if s_c > 0 else 0.0, marker_share_antibody_weighted=float(p_c[mk].sum()) if s_c > 0 else 0.0,
                    top_antibody_candidates=";".join(f"{g}({a_})" for g, a_ in sorted(zip(df.gene_primary.fillna("?").to_numpy()[inw], df.antibodies.to_numpy()[inw]), key=lambda x: -x[1])[:5])))
W = pd.concat([df[["accession", "gene_primary", "mw_kda", "audit_priority", "antibodies", "has_ab", "wide_ab", "is_marker_b"]].reset_index(drop=True), pd.DataFrame(rec)], axis=1)
W.to_csv(OUT / "protein_window_antibody_pool.tsv.gz", sep="\t", index=False, compression="gzip")

# documented relabelling pairs: antibody counts and marker status of the sources
P = pd.read_csv(RES / "13_pair_level/pairs_analysed.tsv", sep="\t")
P = P[P.evidence_class.isin(["label_corrected", "source_image_label"])].drop_duplicates(["claimed", "source"])
A = df.drop_duplicates("g").set_index("g")
P["src_ab"] = P.source.str.upper().map(A.antibodies); P["clm_ab"] = P.claimed.str.upper().map(A.antibodies)
P = P.dropna(subset=["src_ab", "clm_ab"])
# null: random proteins matched to the source mass (+-10%)
null_med, null_wide = [], []
for _ in range(5000):
    pick = []
    for m_ in P.mw_source:
        cand = np.where(np.abs(mw - m_) <= 0.10 * m_)[0]; pick.append(df.antibodies.iat[rng.choice(cand)])
    pick = np.array(pick); null_med.append(np.median(pick)); null_wide.append((pick >= WIDE).mean())
obs_med = float(P.src_ab.median()); obs_wide = float((P.src_ab >= WIDE).mean())
# rank of the documented source among candidates within +-10% of its mass: all proteins versus antibody-weighted (more antibodies ranked first)
rk_all, rk_ab = [], []
for r in P.itertuples():
    m_ = r.mw_source; cand = df[np.abs(mw - m_) <= 0.10 * m_]
    rk_all.append(len(cand)); s = cand.antibodies.to_numpy(); rk_ab.append(int((s > r.src_ab).sum()) + 1)
pairs = dict(n_pairs=len(P), source_median_antibodies=obs_med, null_median_antibodies_mass_matched=float(np.median(null_med)),
             P_median=float((1 + (np.array(null_med) >= obs_med).sum()) / (1 + len(null_med))),
             source_pct_wide=100 * obs_wide, null_pct_wide_mass_matched=100 * float(np.mean(null_wide)),
             P_wide=float((1 + (np.array(null_wide) >= obs_wide).sum()) / (1 + len(null_wide))),
             claimed_median_antibodies=float(P.clm_ab.median()), sources_with_any_antibody=int((P.src_ab >= 1).sum()),
             median_candidates_within_10pct=float(np.median(rk_all)), median_rank_of_source_by_antibody_count=float(np.median(rk_ab)),
             median_rank_pct_by_antibody_count=100 * float(np.median(np.array(rk_ab) / np.array(rk_all))), n_source_markers=int(P.source_is_marker.sum()))
P["claimed_is_marker"] = P.claimed.str.upper().map(A.is_marker_b).fillna(False).astype(bool)
P["within_10pct"] = (np.abs(P.mw_source - P.mw_claimed) <= 0.10 * P.mw_claimed)
# distinct sources (pseudo-replication: several pairs share a source)
D_ = P.drop_duplicates("source"); dn = []
for _ in range(5000):
    dn.append(np.median([df.antibodies.iat[rng.choice(np.where(np.abs(mw - m_) <= 0.10 * m_)[0])] for m_ in D_.mw_source]))
pairs.update(n_distinct_sources=len(D_), distinct_source_median_antibodies=float(D_.src_ab.median()), distinct_null_median=float(np.median(dn)),
             distinct_P=float((1 + (np.array(dn) >= D_.src_ab.median()).sum()) / (1 + len(dn))),
             n_marker_source_pairs=int(P.source_is_marker.sum()), n_marker_for_marker=int((P.source_is_marker & P.claimed_is_marker).sum()),
             n_marker_for_target=int((P.source_is_marker & ~P.claimed_is_marker).sum()), n_source_within_10pct=int(P.within_10pct.sum()),
             n_marker_source_within_10pct=int((P.source_is_marker & P.within_10pct).sum()))
P[["claimed", "source", "mw_claimed", "mw_source", "src_ab", "clm_ab", "source_is_marker", "claimed_is_marker", "within_10pct"]].assign(rank_by_antibodies=rk_ab, candidates_within_10pct=rk_all).to_csv(OUT / "pairs_antibody_counts.tsv", sep="\t", index=False)

# summary
S = dict(source="UniProt cross-references (Antibodypedia, CPTC, ABCD), REST download 30 Nov 2026; HPA v26 western-blot verification",
         n_proteins=len(df), n_with_any_antibody=int(df.has_ab.sum()), pct_with_any_antibody=100 * float(df.has_ab.mean()),
         n_wide=int(df.wide_ab.sum()), pct_wide=100 * float(df.wide_ab.mean()), wide_threshold=WIDE,
         median_antibodies=float(df.antibodies.median()), n_markers=int(df.is_marker_b.sum()), median_antibodies_markers=float(df[df.is_marker_b].antibodies.median()),
         pct_markers_wide=100 * float(df[df.is_marker_b].wide_ab.mean()), n_hpa_wb_supported=int((df.hpa_wb_supported > 0).sum()), n_gene_symbol_fallback=int(df.antibody_count_source.eq("gene-symbol fallback").sum()),
         n_no_crossref=int(df.antibody_count_source.eq("no Antibodypedia cross-reference").sum()),
         window_median_candidates=float(W.n_window.median()), window_median_candidates_ab=float(W.n_window_ab.median()), window_median_candidates_wide=float(W.n_window_wide.median()),
         window_median_marker_ab=float(W.n_window_marker_ab.median()), pct_proteins_with_marker_ab_in_window=100 * float((W.n_window_marker_ab > 0).mean()),
         median_ecn_all=float(W.ecn_all.median()), median_ecn_ab=float(W.ecn_ab.median()), median_marker_share_ab_pct=100 * float(W.marker_share_ab.median()),
         median_ecn_antibody_weighted=float(W.ecn_antibody_weighted.median()), median_marker_share_antibody_weighted_pct=100 * float(W.marker_share_antibody_weighted.median()),
         pct_proteins_marker_share_aw_ge10=100 * float((W.marker_share_antibody_weighted >= 0.10).mean()),
         pairs_source_marker_share_aw_median_pct=None,
         spearman_antibodies_vs_publications=None,
         high_priority_pct_wide=100 * float(df[df.audit_priority == "high"].wide_ab.mean()), routine_pct_wide=100 * float(df[df.audit_priority == "routine"].wide_ab.mean()),
         proteins_without_antibody_in_high_bins=int(((~df.has_ab) & (df.audit_priority == "high")).sum()), pairs=pairs)
try:
    pub = pd.read_csv(RES / "16_source_ranking/gene_features_human.tsv", sep="\t") if (RES / "16_source_ranking/gene_features_human.tsv").exists() else None
    if pub is not None and "log_publications" in pub:
        m_ = df[["accession", "antibodies"]].merge(pub[["accession", "log_publications"]], on="accession")
        S["spearman_antibodies_vs_publications"] = float(m_.antibodies.rank().corr(m_.log_publications.rank()))
except Exception as ex: print("publication correlation skipped:", ex)
Wi = W.set_index(W.gene_primary.fillna("").str.upper())
S["pairs_source_marker_share_aw_median_pct"] = 100 * float(np.median([Wi.marker_share_antibody_weighted.get(c.upper(), np.nan) for c in P.claimed if c.upper() in Wi.index]))
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S, indent=1))
def _flat(d, p=""):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, p + k + ".")
        else: yield (p + k, v)
pd.DataFrame(list(_flat(S)), columns=["quantity", "value"]).to_csv(OUT / "summary_flat.tsv", sep="\t", index=False)   # for Additional file 6
