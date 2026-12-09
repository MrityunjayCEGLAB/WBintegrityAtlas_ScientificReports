"""Step 70: experimentally documented antibody cross-reactivity as a test of the co-migration map (Figure 6).

Input: inputs/antibody_cross_reactivity/documented_cross_reactivity.tsv (35 antibody-off-target observations curated from 12 publications, each with a
verbatim quotation; evidence classes kept separate). Isoform sequences of MAPT and MAP2: UniProt (isoforms_MAPT_MAP2_uniprot.fasta).
For every observation with both proteins in the human atlas:
  mass relation   - relative mass difference 100 |M_off - M_target| / M_target on theoretical and gel masses (atlas), on the reported band positions where the
                    source gives both, and for MAPT-MAP2 on the isoforms that co-migrate (2N Tau P10636-8, MAP2c P11137-2);
  sequence        - longest identical stretch between the two canonical sequences and global identity (PairwiseAligner, BLOSUM62, gap -10/-0.5);
  map             - whether the pair is linked in the co-migration map (shared HPA antigen stretch or IEDB epitope, step 45/45b);
  rank            - rank of the documented off-target among all 20,652 human proteins ordered by the longest stretch shared with the target (ties take the
                    mean rank), with recall within the top 10 and 50 and the reciprocal rank;
  expectation     - share of the proteome within 10% of the target's gel mass, the probability that a random off-target co-migrates.
Outputs: results/70_cross_reactivity_benchmark/ (pairs.tsv, summary.json, summary_table.tsv)."""
import gzip, json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RES as R, REV
IN = REV / "inputs/antibody_cross_reactivity"; OUT = R / "70_cross_reactivity_benchmark"; OUT.mkdir(parents=True, exist_ok=True)

def read_fasta(p):
    op = gzip.open if str(p).endswith(".gz") else open; s, a, b = {}, None, []
    with op(p, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if a: s[a] = "".join(b)
                a = ln[1:].split("|")[1]; b = []
            else: b.append(ln.strip())
    if a: s[a] = "".join(b)
    return s

W = {'A': 71.0788, 'R': 156.1875, 'N': 114.1038, 'D': 115.0886, 'C': 103.1388, 'E': 129.1155, 'Q': 128.1307, 'G': 57.0519, 'H': 137.1411, 'I': 113.1594, 'L': 113.1594,
     'K': 128.1741, 'M': 131.1926, 'F': 147.1766, 'P': 97.1167, 'S': 87.0782, 'T': 101.1051, 'W': 186.2132, 'Y': 163.1760, 'V': 99.1326}
mass = lambda q: (sum(W.get(c, 110.0) for c in q) + 18.015) / 1000
seq = read_fasta(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz"); iso = read_fasta(IN / "isoforms_MAPT_MAP2_uniprot.fasta")
ap = pd.read_csv(R / "28_apparent_mass_atlas/apparent_mass_human.tsv.gz", sep="\t"); ap = ap[ap.gene_primary.notna()].drop_duplicates("gene_primary").set_index("gene_primary")
acc = ap.accession.to_dict(); allacc = [a for a in ap.accession if a in seq]; gel = dict(zip(ap.accession, ap.apparent_kda))
B = pd.read_csv(IN / "documented_cross_reactivity.tsv", sep="\t", dtype=str).fillna("")
LH = pd.read_csv(R / "45_immunogen_cross_reactivity/antibody_offtarget_links.tsv.gz", sep="\t"); LE = pd.read_csv(R / "45_immunogen_cross_reactivity/iedb_epitope_links.tsv.gz", sep="\t")
hpa = set(zip(LH.target_gene, LH.offtarget_gene)); iedb = set(zip(LE.source_gene, LE.other_gene)) | set(zip(LE.other_gene, LE.source_gene))


def lcs_len(a, b, kmin=4):
    """length of the longest identical stretch shared by a and b"""
    best, k = 0, kmin
    while True:
        S = {a[i:i + k] for i in range(len(a) - k + 1)}
        if not S or not any(b[j:j + k] in S for j in range(len(b) - k + 1)): return best
        best = k; k += 1


def best_stretch_all(target_seq, kmin=5):
    """longest identical stretch between the target and every proteome protein (seed with kmin-mers, extend maximally)"""
    idx = {}
    for i in range(len(target_seq) - kmin + 1): idx.setdefault(target_seq[i:i + kmin], []).append(i)
    out = {}
    for a in allacc:
        s = seq[a]; best = 0
        for j in range(len(s) - kmin + 1):
            hits = idx.get(s[j:j + kmin])
            if not hits: continue
            for i in hits:
                L = kmin
                while i + L < len(target_seq) and j + L < len(s) and target_seq[i + L] == s[j + L]: L += 1
                if L > best: best = L
        out[a] = best
    return out


from Bio import Align
from Bio.Align import substitution_matrices
al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "global"
def ident(a, b):
    ok = set("ARNDCQEGHILKMFPSTWYVBZX"); a = "".join(c if c in ok else "X" for c in a); b = "".join(c if c in ok else "X" for c in b)
    return al.align(a, b)[0].counts().identities / max(len(a), len(b))

def mid(x):
    try: v = [float(t) for t in x.replace("(isoform)", "").strip().split("-")]; return sum(v) / len(v)
    except Exception: return np.nan

rank_cache, rows = {}, []
for _, r in B.iterrows():
    t, o = r.target_gene, r.off_target_gene
    d = dict(r)
    if t not in acc or o not in acc: rows.append(d); continue
    ta, oa = acc[t], acc[o]; mt, mo = ap.loc[t, "mw_kda"], ap.loc[o, "mw_kda"]; gt, go = ap.loc[t, "apparent_kda"], ap.loc[o, "apparent_kda"]
    d.update(target_acc=ta, off_acc=oa, target_mw=round(mt, 2), off_mw=round(mo, 2), target_gel=round(gt, 2), off_gel=round(go, 2),
             dmw_theoretical_pct=round(100 * abs(mo - mt) / mt, 1), dmw_gel_pct=round(100 * abs(go - gt) / gt, 1))
    d["within10_gel"] = d["dmw_gel_pct"] <= 10; d["within10_theoretical"] = d["dmw_theoretical_pct"] <= 10
    bt, bo = mid(r.target_band_kda_reported), mid(r.off_target_band_kda_reported)
    if bt == bt and bo == bo: d["dmw_reported_pct"] = round(100 * abs(bo - bt) / bt, 1)
    if t == "MAPT" and o == "MAP2":
        mi_t, mi_o = mass(iso["P10636-8"]), mass(iso["P11137-2"]); d["isoform_masses_kda"] = f"{mi_t:.2f} / {mi_o:.2f}"; d["dmw_isoform_pct"] = round(100 * abs(mi_o - mi_t) / mi_t, 1)
    d["longest_shared_stretch"] = lcs_len(seq[ta], seq[oa]); d["global_identity_pct"] = round(100 * ident(seq[ta], seq[oa]), 1)
    im = str(r.get("immunogen", "") or "")
    if im:                                            # immunogen region of the target (residue range) or peptide/epitope sequence
        reg = seq[ta][int(im.split("-")[0]) - 1:int(im.split("-")[1])] if im[0].isdigit() else im
        d["immunogen_in_target"] = reg in seq[ta]; d["immunogen_longest_shared_with_off"] = lcs_len(reg, seq[oa], kmin=3)
    d["linked_in_map"] = ((t, o) in hpa) or ((t, o) in iedb); d["linked_hpa"] = (t, o) in hpa; d["linked_iedb"] = (t, o) in iedb
    if ta not in rank_cache:
        st = best_stretch_all(seq[ta]); st.pop(ta, None)
        v = pd.Series(st); rank_cache[ta] = v.rank(ascending=False, method="average")
        print("ranked", t, flush=True)
    d["rank_by_shared_stretch"] = float(rank_cache[ta].get(oa, np.nan)); d["n_ranked"] = int(len(rank_cache[ta]))
    gm = np.array([gel[a] for a in allacc if a != ta], float); d["expected_within10_gel_pct"] = round(100 * float(np.mean(np.abs(gm / gt - 1) <= 0.10)), 1)
    rows.append(d)
P = pd.DataFrame(rows); P.to_csv(OUT / "pairs.tsv", sep="\t", index=False)

wb = P[P.evidence_class.str.startswith("western blot") & P.target_acc.notna()]
pos = wb[(wb.result == "positive") & ~wb.evidence_class.str.contains("unresolved")]; neg = wb[wb.result == "negative"]
def grp(D):
    if not len(D): return {}
    D = D.copy()
    for c in ("within10_gel", "within10_theoretical", "linked_in_map"): D[c] = D[c].astype(str).str.lower().eq("true")
    rk = D.rank_by_shared_stretch
    return dict(n=int(len(D)), n_pairs=int(D[["target_gene", "off_target_gene"]].drop_duplicates().shape[0]), within10_gel=int(D.within10_gel.sum()),
                within10_theoretical=int(D.within10_theoretical.sum()), median_dmw_gel_pct=float(D.dmw_gel_pct.median()),
                median_longest_stretch=float(D.longest_shared_stretch.median()), share_stretch_ge8=int((D.longest_shared_stretch >= 8).sum()),
                linked_in_map=int(D.linked_in_map.sum()), top10=int((rk <= 10).sum()), top50=int((rk <= 50).sum()), mrr=float((1 / rk).mean()),
                expected_within10_gel_pct_mean=float(D.expected_within10_gel_pct.mean()))
S = dict(n_observations=int(len(B)), n_publications=int(B.source.str.split(";").str[0].nunique()), evidence_classes=B.evidence_class.value_counts().to_dict(),
         wb_positive=grp(pos), wb_positive_paralogue=grp(pos[pos.relationship.str.startswith("paralogue")]), wb_positive_unrelated=grp(pos[~pos.relationship.str.startswith("paralogue")]),
         wb_negative=grp(neg), wb_negative_paralogue=grp(neg[neg.relationship.str.startswith("paralogue")]), wb_negative_unrelated=grp(neg[~neg.relationship.str.startswith("paralogue")]))
# distinct positive pairs (one row per protein pair, so that six Tau antibodies count once)
dp = pos.drop_duplicates(["target_gene", "off_target_gene"]); S["wb_positive_distinct_pairs"] = grp(dp)
S["wb_positive_distinct_pairs"]["list"] = [f"{a}->{b}" for a, b in zip(dp.target_gene, dp.off_target_gene)]
from scipy.stats import binom
_k = int(dp.within10_gel.astype(str).str.lower().eq("true").sum()); _p = float(dp.expected_within10_gel_pct.mean()) / 100
S["wb_positive_distinct_pairs"]["binomial_P_within10_gel"] = float(binom.sf(_k - 1, len(dp), _p))
_k_iso = _k + int(((dp.target_gene == "MAPT") & (dp.dmw_isoform_pct <= 10)).sum())
S["wb_positive_distinct_pairs"]["within10_gel_or_isoform"] = _k_iso; S["wb_positive_distinct_pairs"]["binomial_P_within10_gel_or_isoform"] = float(binom.sf(_k_iso - 1, len(dp), _p))
dn = neg.drop_duplicates(["target_gene", "off_target_gene"]); S["wb_negative_distinct_pairs"] = grp(dn)
json.dump(S, open(OUT / "summary.json", "w"), indent=1, default=float)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(P[["pair_id", "target_gene", "off_target_gene", "result", "relationship", "dmw_theoretical_pct", "dmw_gel_pct", "dmw_reported_pct", "dmw_isoform_pct",
         "longest_shared_stretch", "global_identity_pct", "linked_in_map", "rank_by_shared_stretch", "expected_within10_gel_pct"] + [c for c in ("immunogen", "immunogen_longest_shared_with_off") if c in P]].to_string(index=False))
print(json.dumps({k: v for k, v in S.items() if k.startswith("wb_")}, indent=1, default=float))
# flat summary table (Additional file 6)
_lab = {"wb_positive_distinct_pairs": "Western blot, cross-reacting (distinct protein pairs)", "wb_positive_paralogue": "Western blot, cross-reacting paralogues (antibodies)",
        "wb_positive_unrelated": "Western blot, cross-reacting unrelated proteins (antibodies)", "wb_negative_distinct_pairs": "Western blot, tested negative (distinct protein pairs)",
        "wb_negative_paralogue": "Western blot, tested negative paralogues (antibodies)", "wb_negative_unrelated": "Western blot, tested negative unrelated proteins (antibodies)"}
pd.DataFrame([dict(group=_lab[k], **{c: v for c, v in S[k].items() if c != "list"}) for k in _lab]).to_csv(OUT / "summary_table.tsv", sep="\t", index=False)
