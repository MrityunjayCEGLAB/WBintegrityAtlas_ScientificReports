"""Step 14: cross-species transfer, tested on orthologous proteins (do they keep their audit class and ambiguity percentile?).

Orthologues = same gene symbol (case-insensitive) in Swiss-Prot-reviewed entries of human and the other vertebrate proteomes (a conservative 1:1 proxy).
Metrics: |delta MW| between orthologs, concordance of 2-kDa neighbourhood priority class (Cohen kappa) between species, rank correlation of the
species-internal ambiguity percentile (a species-neutral score) and of raw ECN and ECN as % of the proteome.
Outputs: results/14_ortholog_transfer/"""
import sys; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_engine import *
from wbr_pipeline import fasta_flags
from scipy.stats import spearmanr
out = RES / "14_ortholog_transfer"; out.mkdir(parents=True, exist_ok=True)
def prep(sp):
    """Swiss-Prot entries of one species with a gene symbol (one per symbol), with ECN percentile and ECN as a fraction of the proteome."""
    d = load_atlas(sp); fl = fasta_flags(SPECIES[sp]["fasta"]); d["db"] = d.accession.map(fl); d["g"] = d.gene_primary.fillna("").str.upper()
    if "mw_effective_candidate_number" not in d: m = d.mw_kda.to_numpy(float); d["mw_effective_candidate_number"] = ecn_at(m, m, 1.0)
    d["ecn_pct"] = d.mw_effective_candidate_number.rank(pct=True); d["ecn_frac"] = d.mw_effective_candidate_number / len(d); return d[(d.db == "sp") & (d.g != "")].drop_duplicates("g")
H = prep("human"); rows = []
for sp in ["mouse", "chicken", "cow", "fruitfly", "yeast"]:
    O = prep(sp); m = H.merge(O, on="g", suffixes=("_h", "_o"))
    if len(m) < 30: rows.append(dict(species=sp, n_orthologs=len(m))); continue
    dm = (m.mw_kda_h - m.mw_kda_o).abs()
    rows.append(dict(species=sp, n_orthologs=len(m), median_abs_delta_mw_kda=float(dm.median()), pct_within_2kDa=100 * float((dm <= 2).mean()), pct_within_5pct_relative=100 * float(((dm / m.mw_kda_h) <= 0.05).mean()),
        class_concordance_pct=100 * float((m.audit_priority_h == m.audit_priority_o).mean()), kappa_priority_class=cohen_kappa(m.audit_priority_h, m.audit_priority_o),
        pct_human_high_also_high=100 * float((m.audit_priority_o[m.audit_priority_h == "high"] == "high").mean()), spearman_ecn_percentile=float(spearmanr(m.ecn_pct_h, m.ecn_pct_o)[0]),
        spearman_raw_ecn=float(spearmanr(m.mw_effective_candidate_number_h, m.mw_effective_candidate_number_o)[0]), median_ecn_ratio_other_over_human=float((m.mw_effective_candidate_number_o / m.mw_effective_candidate_number_h).median()),
        median_ecn_frac_ratio=float((m.ecn_frac_o / m.ecn_frac_h).median())))
R = pd.DataFrame(rows); R.to_csv(out / "ortholog_transfer.tsv", sep="\t", index=False); pd.set_option("display.width", 250); print(R.round(3).T.to_string())
