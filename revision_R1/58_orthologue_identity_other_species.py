"""Step 58: can gel masses measured in human be transferred to cow, chicken, fruit fly and budding yeast?

Background (step 53): in mouse, transferring the human gel/theoretical ratio of the orthologue placed more proteins within 10% of the measured gel mass, but in the
independent mouse data set (ESBL, gel-slice proteomics of kidney cells) the gain depended on sequence identity: +4.8 percentage points at identity >= 0.90,
+11.5 at 0.70-0.90 and none below 0.70 (-2.2; 95% CI -11.0 to 6.6). No proteome-scale gel masses exist for the other four species, so a transfer to them
cannot be tested directly; this step measures how many of their proteins have a human counterpart with a measured gel mass and how similar the two are.

Orthologues are matched by gene symbol (as for mouse); the identity of up to 1,500 randomly chosen pairs per species is computed as in step 53
(Biopython PairwiseAligner, global, BLOSUM62, gap open -10, extend -0.5; identical positions / longer length).
Outputs: results/58_orthologue_identity/summary.json, pairs_sample.tsv."""
import gzip, json, pathlib, sys
import numpy as np, pandas as pd
from joblib import Parallel, delayed
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from wbr_engine import load_atlas
from common import REV, RES, GH as _GH; OUT = RES / "58_orthologue_identity"; OUT.mkdir(parents=True, exist_ok=True)
GH = _GH / "datasets_used"
FA = {"cow": "cow_UP000009136_9913.fasta", "chicken": "chicken_UP000000539_9031.fasta", "fruitfly": "UP000000803_7227.fasta", "yeast": "UP000002311_559292.fasta"}

def read_fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open; seqs, acc, buf = {}, None, []
    with op(path, "rt") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if acc: seqs[acc] = "".join(buf)
                acc = ln[1:].split("|")[1] if "|" in ln else ln[1:].split()[0]; buf = []
            else: buf.append(ln.strip())
    if acc: seqs[acc] = "".join(buf)
    return seqs

hs = read_fasta(REV / "inputs/human_UP000005640_9606_current_release.fasta.gz")
obs = pd.read_csv(RES / "22_observed_mw/protein_level_observed_vs_theoretical.tsv", sep="\t")
H = load_atlas("human")[["accession", "gene_primary"]]; H["G"] = H.gene_primary.fillna("").str.upper()
measured = set(obs.acc); h_by_g = {}
for a, g in zip(H.accession, H.G):
    if g and a in measured and a in hs: h_by_g.setdefault(g, a)

def ident(a, b):
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -10; al.extend_gap_score = -0.5; al.mode = "global"
    import re as _re; a, b = (_re.sub(r"[^ARNDCQEGHILKMFPSTWYVBZX]", "X", s.upper()) for s in (a, b))      # U, O and other letters -> X
    c = al.align(a, b)[0].counts(); return c.identities / max(len(a), len(b))

S, rows = {}, []
rng = np.random.default_rng(58)
for sp, fn in FA.items():
    A = load_atlas(sp)[["accession", "gene_primary"]]; A["G"] = A.gene_primary.fillna("").str.upper()
    seq = read_fasta(GH / fn)
    A = A[A.accession.isin(seq)]
    A["h_acc"] = A.G.map(h_by_g); M = A[A.h_acc.notna()].drop_duplicates("accession")
    take = M.sample(min(1500, len(M)), random_state=58) if len(M) else M
    idv = Parallel(n_jobs=16, batch_size=32)(delayed(ident)(hs[h], seq[a]) for h, a in zip(take.h_acc, take.accession))
    take = take.assign(identity=idv, species=sp); rows.append(take)
    iv = np.array(idv, float)
    S[sp] = dict(n_proteins=int(len(A)), n_with_measured_human_counterpart_by_symbol=int(len(M)), pct_with_measured_human_counterpart=100 * len(M) / max(1, len(A)),
                 n_identity_sampled=int(len(iv)), median_identity=float(np.median(iv)) if len(iv) else None,
                 pct_identity_ge_0_70=100 * float((iv >= 0.70).mean()) if len(iv) else None, pct_identity_ge_0_90=100 * float((iv >= 0.90).mean()) if len(iv) else None,
                 pct_of_all_proteins_transferable_ge_0_70=100 * len(M) / max(1, len(A)) * (float((iv >= 0.70).mean()) if len(iv) else 0))
    print(sp, S[sp])
pd.concat(rows).to_csv(OUT / "pairs_sample.tsv", sep="\t", index=False)
mt = pd.read_csv(RES / "53_other_species_resources/ortholog_gel_shift_transfer.tsv", sep="\t")
esbl = mt[mt.dataset.str.startswith("mouse ESBL")].set_index("subset")
S["mouse_independent_test_gain_by_identity"] = {k: dict(diff_pp=float(esbl.loc[k, "diff_transfer_vs_theor_pp"]), ci_lo=float(esbl.loc[k, "ci_lo"]), ci_hi=float(esbl.loc[k, "ci_hi"]), n=int(esbl.loc[k, "n"]))
                                                for k in ("identity >= 0.90", "identity 0.70-0.90", "identity < 0.70")}
S["decision"] = ("Gel masses are not transferred to cow, chicken, fruit fly or yeast: no measured gel masses exist to test a transfer in these species, the mouse test shows "
                 "that the gain disappears below 70% identity, and most of their proteins either lack a symbol-matched human counterpart with a measured gel mass or fall "
                 "below that identity. The atlas for these species uses theoretical masses, as in the submitted analyses (Tables 2, S1, S2).")
(OUT / "summary.json").write_text(json.dumps(S, indent=1)); print(json.dumps(S["mouse_independent_test_gain_by_identity"]))
