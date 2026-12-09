"""Run the released WB-IntegrityAtlas annotation, scoring and Gaussian-ambiguity code on any FASTA subset.

The computations are those of the released functions (wb_integrity_atlas_externalized.py, wb_mw_auditability.py); this module only connects them,
so that the sensitivity analyses (Swiss-Prot only, isoforms, processed forms, expression filters, ...) are directly comparable with the original atlas.
"""
import sys, re
from wbr_engine import *

CFG = {  # configuration folders (markers, signalling prefixes, family patterns) used for each species in the original atlas
    "human":   GH / "configs", "mouse": GH / "configs", "cow": GH / "configs", "chicken": GH / "configs",
    "fruitfly": ROOT / "wb_atlas_latest2/wb_atlas_update/wb_integrity_model_organisms_run_bundle/drosophila/configs",
    "yeast":    ROOT / "wb_atlas_latest2/wb_atlas_update/wb_integrity_model_organisms_run_bundle/yeast/configs",
}
if SELF_CONTAINED:   # the fruit-fly and yeast configuration files of the original run are identical to those in the repository's configs/ folder
    CFG["fruitfly"] = CFG["yeast"] = GH / "configs"
CFG_PREFIX = {"human": "human", "mouse": "mouse", "cow": "cow", "chicken": "chicken", "fruitfly": "drosophila", "yeast": "yeast"}

def read_fasta_df(fasta, keep=None):
    A = atlas_module()
    prots = A.read_fasta(str(fasta))
    rows = []
    for p in prots:
        rows.append(dict(accession=p.accession, entry_name=p.entry_name, gene_primary=p.gene_primary, protein_name=p.protein_name, length_aa=len(p.sequence), mass_da=A.protein_mass_da(p.sequence)))
    df = pd.DataFrame(rows); df["mw_kda"] = df.mass_da / 1000.0
    return df

def fasta_flags(fasta):
    """accession -> 'sp' or 'tr' parsed from the original FASTA header."""
    flags = {}
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                parts = line[1:].split("|", 2)
                if len(parts) >= 2: flags[parts[1]] = parts[0]
    return flags

def annotate_df(df, species, bin_kda=2.0):
    A = atlas_module(); c = CFG[species]; pre = CFG_PREFIX[species]
    mk = A.load_marker_file(str(c / f"{pre}_marker_genes.tsv")); sg = A.load_signaling_prefix_file(str(c / f"{pre}_signaling_prefixes.tsv")); fm = A.load_family_pattern_file(str(c / f"{pre}_family_patterns.tsv"))
    df = df.sort_values(["mw_kda", "gene_primary", "accession"]).reset_index(drop=True)
    d, bins = A.annotate(df, mk, sg, fm, bin_kda)
    return d, bins

def add_continuous(d, sigma=1.0):
    m = d.mw_kda.to_numpy(float)
    d = d.copy(); d["mw_effective_candidate_number"] = ecn_at(m, m, sigma)
    return d

def summarise(d, bins, label, species, ref_bins=None, ref_land=None):
    # one summary row per data set; optional comparison with reference bins and ECN landscape
    m = d.mw_kda.to_numpy(float); n = len(d)
    bins = bins.copy(); hi = bins[bins.audit_priority == "high"]; top = bins.sort_values("audit_burden_score", ascending=False).iloc[0]; crowd = bins.sort_values("protein_count", ascending=False).iloc[0]
    g, e = grid_landscape(m, 1.0); pk, a, b, mx = high_region(g, e, 0.8)
    ecn = d.mw_effective_candidate_number.to_numpy(float) if "mw_effective_candidate_number" in d else ecn_at(m, m, 1.0)
    row = dict(dataset=label, species=species, n_proteins=n, median_mw=float(np.median(m)), pct_lt50=100 * float(np.mean(m < 50)), pct_lt100=100 * float(np.mean(m < 100)), n_bins=len(bins),
               most_crowded_bin=f"{crowd.bin_start_kda:g}-{crowd.bin_end_kda:g} ({int(crowd.protein_count)})", n_high_bins=len(hi), pct_bins_high=100 * len(hi) / len(bins), pct_proteins_in_high=100 * hi.protein_count.sum() / n,
               pct_proteins_in_elevated_or_high=100 * bins[bins.audit_priority.isin(["high", "elevated"])].protein_count.sum() / n,
               top_scoring_bin=f"{top.bin_start_kda:g}-{top.bin_end_kda:g}", top_score=float(top.audit_burden_score), top_N=int(top.protein_count), top_M=int(top.marker_count), top_S=int(top.signaling_prefix_count), top_F=int(top.family_count),
               n_markers=int(d.is_marker.sum()), n_signalling=int(d.is_signaling_prefix.sum()), n_family_tagged=int((d.families.fillna("") != "").sum()),
               ECN_median=float(np.median(ecn)), ECN_mean=float(np.mean(ecn)), ECN_max=float(np.max(ecn)), ECN_median_over_N_pct=100 * float(np.median(ecn)) / n,
               landscape_peak_mw=pk, landscape_region80=f"{a:g}-{b:g}")
    if ref_bins is not None:
        rb = ref_bins.set_index("bin_start_kda"); cb = bins.set_index("bin_start_kda"); common = rb.index.intersection(cb.index)
        row["spearman_bin_score_vs_reference"] = float(spearmanr(rb.loc[common, "audit_burden_score"], cb.loc[common, "audit_burden_score"])[0])
        row["jaccard_high_bins_vs_reference"] = jaccard(set(rb.index[rb.audit_priority == "high"]), set(cb.index[cb.audit_priority == "high"]))
    if ref_land is not None:
        gi, ei = ref_land; row["spearman_landscape_vs_reference_0_150kDa"] = float(spearmanr(np.interp(g[g <= 150], gi, ei), e[g <= 150])[0]) if False else float(spearmanr(ei[gi <= 150], e[g <= 150])[0])
    return row, (g, e)
from scipy.stats import spearmanr
