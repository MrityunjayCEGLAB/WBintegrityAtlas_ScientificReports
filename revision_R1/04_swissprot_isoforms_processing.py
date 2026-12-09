"""Step 4: dependence of the atlas on the proteome definition, on proteoforms and on proteolytic processing.

A. Swiss-Prot-only (reviewed) re-analysis of every species; for mouse the Swiss-Prot-only atlas is also written out in full.
B. Alternative candidate pools for human and mouse: canonical only (submitted), canonical + Swiss-Prot isoforms, canonical + all UniProt 'additional' sequences.
C. Proteolytic processing (human Swiss-Prot canonical): masses recomputed after removing initiator Met, signal / transit peptides and propeptides; and, as an
   extreme scenario, only the largest annotated mature chain; illustrative glycosylation shift.
D. Monte-Carlo stability of the neighbourhood priority class to apparent-mass error (SDS-PAGE migration uncertainty, 5-20 %).
Outputs: results/04_proteome_definition/
"""
import sys, gzip, re, io; sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from wbr_pipeline import *
import warnings; warnings.filterwarnings("ignore")
out = RES / "04_proteome_definition"; out.mkdir(parents=True, exist_ok=True)
INP = REV / "inputs"
rng = np.random.default_rng(20261128)

# A. Swiss-Prot-only
rows, refs = [], {}
for sp, info in SPECIES.items():
    df = read_fasta_df(info["fasta"]); flags = fasta_flags(info["fasta"]); df["db"] = df.accession.map(flags)
    d, bins = annotate_df(df, sp); d = add_continuous(d); row, land = summarise(d, bins, "full reference proteome (as submitted)", sp); rows.append(row); refs[sp] = (bins, land)
    d["db"] = d.accession.map(flags)
    if sp == "mouse": d.to_csv(out / "mouse_full_reference_atlas_recomputed.csv.gz", index=False)
    dsp = df[df.db == "sp"].copy()
    d2, bins2 = annotate_df(dsp.drop(columns=["db"]), sp); d2 = add_continuous(d2)
    row2, land2 = summarise(d2, bins2, "Swiss-Prot (reviewed) entries only", sp, ref_bins=bins, ref_land=land); rows.append(row2)
    if sp == "mouse":
        d2.to_csv(out / "mouse_swissprot_only_protein_atlas.csv", index=False); bins2.to_csv(out / "mouse_swissprot_only_mw_bin_summary.csv", index=False)
        pd.DataFrame(dict(mw_kda=land2[0], ECN=land2[1])).to_csv(out / "mouse_swissprot_only_ECN_landscape.tsv", sep="\t", index=False)
    print(sp, "SP-only done", len(df), len(dsp), flush=True)
pd.DataFrame(rows).to_csv(out / "A_swissprot_only_all_species.tsv", sep="\t", index=False)

# B. isoforms and additional sequences (human and mouse)
rows = []
for sp, pref in [("human", "human_9606"), ("mouse", "mouse_10090")]:
    info = SPECIES[sp]; df0 = read_fasta_df(info["fasta"]); flags = fasta_flags(info["fasta"]); df0["db"] = df0.accession.map(flags)
    add_path = INP / f"{pref}_additional_isoforms.fasta.gz"
    if not add_path.exists(): continue
    tmp = INP / f"{pref}_additional_isoforms.fasta"
    if not tmp.exists(): tmp.write_bytes(gzip.open(add_path).read())
    add = read_fasta_df(tmp); aflags = fasta_flags(tmp); add["db"] = add.accession.map(aflags); add["is_isoform_acc"] = add.accession.str.contains("-")
    print(sp, "additional sequences:", len(add), add.db.value_counts().to_dict(), "isoform-style accessions:", int(add.is_isoform_acc.sum()), flush=True)
    sets = {"canonical only (as submitted)": df0, "canonical + Swiss-Prot isoforms": pd.concat([df0, add[(add.db == "sp") & add.is_isoform_acc]]),
            "canonical + all UniProt 'additional' sequences": pd.concat([df0, add])}
    base_bins = None
    for lab, dd in sets.items():
        dd = dd.drop(columns=["db", "is_isoform_acc"], errors="ignore").drop_duplicates(subset=["accession"])
        d, bins = annotate_df(dd, sp); d = add_continuous(d)
        row, land = summarise(d, bins, lab, sp, ref_bins=base_bins, ref_land=refs[sp][1] if base_bins is not None else None)
        if base_bins is None: base_bins = bins; row0 = row
        rows.append(row)
        # isoforms are distinct sequences, so their mass shift relative to the canonical form is not computed here
        print(sp, lab, len(dd), flush=True)
pd.DataFrame(rows).to_csv(out / "B_isoform_inclusive_human_mouse.tsv", sep="\t", index=False)

# C. processing (human Swiss-Prot canonical)
A = atlas_module()
uf = pd.read_csv(INP / "human_uniprot_features.tsv", sep="\t", low_memory=False)
hdf = read_fasta_df(SPECIES["human"]["fasta"])
seqs = {}; acc = None
with open(SPECIES["human"]["fasta"]) as fh:
    for line in fh:
        line = line.rstrip()
        if line.startswith(">"): acc = line[1:].split("|")[1]; seqs[acc] = []
        else: seqs[acc].append(line)
seqs = {k: "".join(v) for k, v in seqs.items()}
uf = uf.set_index("Entry")
rng_re = re.compile(r"(SIGNAL|TRANSIT|PROPEP|INIT_MET|CHAIN|CARBOHYD)\s+<?(\d+)(?:\.\.>?(\d+))?")
def ranges(txt, kind):
    """(start, end) positions of one UniProt feature type, parsed from a feature column."""
    if not isinstance(txt, str): return []
    return [(int(a), int(b) if b else int(a)) for k, a, b in rng_re.findall(txt) if k == kind]
def mass(seq): return A.protein_mass_da(seq) / 1000.0
proc = []
for a, s in seqs.items():
    L = len(s); rem = np.zeros(L + 1, bool)
    r = uf.loc[a] if a in uf.index else None
    n_gly = 0; chains = []
    if r is not None:
        for col, kind in [("Initiator methionine", "INIT_MET"), ("Signal peptide", "SIGNAL"), ("Transit peptide", "TRANSIT"), ("Propeptide", "PROPEP")]:
            for lo, hi in ranges(r[col], kind): rem[lo:hi + 1] = True
        chains = ranges(r["Chain"], "CHAIN"); n_gly = len(ranges(r["Glycosylation"], "CARBOHYD"))
    keep = "".join(s[i - 1] for i in range(1, L + 1) if not rem[i])
    m0 = mass(s); m1 = mass(keep)
    m2 = m1
    if chains:
        big = max(chains, key=lambda x: x[1] - x[0]); m2 = mass(s[big[0] - 1:big[1]])
    proc.append(dict(accession=a, mw_theoretical=m0, mw_processed=m1, mw_largest_chain=m2, n_glyco_sites=n_gly, glyco_shift_kda=2.5 * n_gly))
P = pd.DataFrame(proc)
P["delta_processed"] = P.mw_processed - P.mw_theoretical; P["delta_chain"] = P.mw_largest_chain - P.mw_theoretical
base_d, base_bins = annotate_df(hdf, "human"); base_d = add_continuous(base_d)
ref_bin_start = base_bins.set_index("bin_start_kda"); prio = ref_bin_start.audit_priority
def prio_of(mw): return prio.reindex(np.floor(np.asarray(mw) / 2) * 2).fillna("routine").to_numpy()   # priority class of the original (unshifted) bin that a shifted band falls into
P["prio_theoretical"] = prio_of(P.mw_theoretical); sumrows = []
for lab, col in [("remove Met1/signal/transit/propeptide", "mw_processed"), ("largest annotated mature chain only", "mw_largest_chain")]:
    d = P[col] - P.mw_theoretical
    pr = prio_of(P[col])
    sumrows.append(dict(scenario=lab, n_proteins=len(P), pct_proteins_mass_changed_gt_0_5kDa=100 * (d.abs() > 0.5).mean(), pct_changed_gt_2kDa=100 * (d.abs() > 2).mean(), pct_changed_gt_5kDa=100 * (d.abs() > 5).mean(),
                        median_abs_shift_kda=float(d.abs().median()), pct_proteins_priority_class_changes=100 * (pr != P.prio_theoretical).mean(),
                        pct_high_to_not_high=100 * ((P.prio_theoretical == "high") & (pr != "high")).sum() / max((P.prio_theoretical == "high").sum(), 1)))
    # rebuild the atlas from the shifted masses (annotations unchanged)
    dd = hdf.merge(P[["accession", col]], on="accession"); dd["mw_kda"] = dd[col]; dd["mass_da"] = dd.mw_kda * 1000
    d2, b2 = annotate_df(dd.drop(columns=[col]), "human"); d2 = add_continuous(d2); row, land = summarise(d2, b2, f"human, masses after: {lab}", "human", ref_bins=base_bins, ref_land=refs["human"][1]); sumrows[-1].update({k: row[k] for k in ["n_high_bins", "pct_proteins_in_high", "top_scoring_bin", "ECN_median", "landscape_peak_mw", "landscape_region80", "spearman_bin_score_vs_reference", "jaccard_high_bins_vs_reference", "spearman_landscape_vs_reference_0_150kDa"]})
# illustrative glycosylation shift
d = P.glyco_shift_kda; pr = prio_of(P.mw_theoretical + d)
sumrows.append(dict(scenario="illustrative: +2.5 kDa per annotated glycosylation site (full occupancy)", n_proteins=len(P), pct_proteins_with_annotated_glycosylation=100 * (P.n_glyco_sites > 0).mean(), pct_proteins_mass_changed_gt_0_5kDa=100 * (d.abs() > 0.5).mean(),
                    pct_changed_gt_2kDa=100 * (d > 2).mean(), pct_changed_gt_5kDa=100 * (d > 5).mean(), median_abs_shift_kda=float(d[d > 0].median()), pct_proteins_priority_class_changes=100 * (pr != P.prio_theoretical).mean(), pct_high_to_not_high=100 * ((P.prio_theoretical == "high") & (pr != "high")).sum() / max((P.prio_theoretical == "high").sum(), 1)))
pd.DataFrame(sumrows).to_csv(out / "C_processing_scenarios_human.tsv", sep="\t", index=False); P.to_csv(out / "C_human_processed_masses.tsv", sep="\t", index=False)
print("processing done", flush=True)

# D. Monte-Carlo apparent-mass error (log-normal, relative SD 5, 10, 20 %)
rows = []
for sp, info in SPECIES.items():
    bins, _ = refs[sp]; pr0 = bins.set_index("bin_start_kda").audit_priority
    d = pd.read_csv(info["atlas"]) if sp != "human" else load_atlas("human"); m = d.mw_kda.to_numpy(float)
    c0 = pr0.reindex(np.floor(m / 2) * 2).fillna("routine").to_numpy()
    for s in [0.05, 0.10, 0.20]:
        same_hi = []; chg = []
        for _ in range(200):
            m2 = m * np.exp(rng.normal(0, s, len(m))); c = pr0.reindex(np.floor(m2 / 2) * 2).fillna("routine").to_numpy()
            chg.append(np.mean(c != c0)); same_hi.append(np.mean(c[c0 == "high"] == "high"))
        rows.append(dict(species=sp, relative_sd_of_apparent_mass=s, pct_proteins_priority_class_changes=100 * np.mean(chg), pct_of_high_priority_proteins_still_high=100 * np.mean(same_hi),
                         pct_all_proteins_that_end_in_high_after_error=100 * np.mean([np.mean(pr0.reindex(np.floor(m * np.exp(rng.normal(0, s, len(m))) / 2) * 2).fillna("routine").to_numpy() == "high") for _ in range(20)])))
pd.DataFrame(rows).to_csv(out / "D_apparent_mass_error_monte_carlo.tsv", sep="\t", index=False)
print("done")
