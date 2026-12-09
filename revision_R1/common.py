"""Shared paths, species table and bin-scoring helpers for the WB-IntegrityAtlas analyses.

All paths are absolute so that scripts can be run from anywhere. On another machine, set WB_ROOT (the folder that holds the inputs/ and results/
working folders and the submitted Additional files) and WB_REPO (this repository); see README_REVISION.md, 'Reproducing the results'.
Without WB_ROOT, and when the authors' working folder does not exist (or when WB_SELF_CONTAINED=1 is set), the repository itself is used:
inputs are read from revision_R1/inputs, results are read from and written to revision_R1/results, the submitted Additional file 1 is read from
revision_R1/inputs/submitted_additional_files (Additional file 2 is human_wb_atlas/mw_bin_summary.csv), and the released tool from the repository root.
"""
import os
from pathlib import Path
import numpy as np, pandas as pd

_AUTHORS_ROOT = Path("/media/disk1/000mrityunjay/research_integrity_paper")
_HERE = Path(__file__).resolve().parent          # revision_R1 folder of the repository
SELF_CONTAINED = os.environ.get("WB_SELF_CONTAINED") == "1" or ("WB_ROOT" not in os.environ and not (_AUTHORS_ROOT / "WB_revision_Nov2026").is_dir())
if SELF_CONTAINED:
    ROOT = _HERE.parent
    REV = _HERE
    SUB = REV / "inputs/submitted_additional_files"
    GH = Path(os.environ.get("WB_REPO", _HERE.parent))
    HUMAN_ADD1 = SUB / "Additional_file_1.tsv.gz"
    HUMAN_ADD2 = GH / "human_wb_atlas/mw_bin_summary.csv"   # identical to the submitted Additional file 2
else:
    ROOT = Path(os.environ.get("WB_ROOT", str(_AUTHORS_ROOT)))
    REV = ROOT / "WB_revision_Nov2026"
    SUB = ROOT / "WBintegrityAtlas_submission"
    GH = Path(os.environ.get("WB_REPO", ROOT / "local_computer_wb_integrity_atlas_25_nov/Research_Integrity_and_Peer_Review/github/WBintegrityAtlas"))
    HUMAN_ADD1 = SUB / "additional files/additional files/Additional_file_1.tsv"
    HUMAN_ADD2 = SUB / "additional files/additional files/Additional_file_2.csv"
RES = REV / "results"

SPECIES = {
    "human":   dict(proteome="UP000005640", taxid=9606,   fasta=GH/"UP000005640_9606.fasta",                 atlas=None),
    "chicken": dict(proteome="UP000000539", taxid=9031,   fasta=GH/"datasets_used/chicken_UP000000539_9031.fasta", atlas=GH/"datasets_used/chicken_wb_atlas/proteome_wb_integrity_atlas.csv"),
    "cow":     dict(proteome="UP000009136", taxid=9913,   fasta=GH/"datasets_used/cow_UP000009136_9913.fasta",     atlas=GH/"datasets_used/cow_wb_atlas/proteome_wb_integrity_atlas.csv"),
    "fruitfly":dict(proteome="UP000000803", taxid=7227,   fasta=GH/"datasets_used/UP000000803_7227.fasta",         atlas=GH/"datasets_used/drosophila_wb_atlas/proteome_wb_integrity_atlas.csv"),
    "mouse":   dict(proteome="UP000000589", taxid=10090,  fasta=GH/"datasets_used/mouse_UP000000589_10090.fasta",  atlas=GH/"datasets_used/mouse_wb_atlas/proteome_wb_integrity_atlas.csv"),
    "yeast":   dict(proteome="UP000002311", taxid=559292, fasta=GH/"datasets_used/UP000002311_559292.fasta",       atlas=GH/"datasets_used/yeast_wb_atlas/proteome_wb_integrity_atlas.csv"),
}

# weights implemented in the released wb_integrity_atlas_externalized.py (line ~369); all atlas tables use them
CODE_W = dict(density=0.05, marker=5.0, signaling=1.5, family=0.75, cap=400)
# weights printed in Eq. 1 of the submitted manuscript, which differ from those in the code
PRINTED_W = dict(density=0.06, marker=4.0, signaling=1.75, family=0.25, cap=400)


def load_atlas(species):
    if species == "human":
        return pd.read_csv(HUMAN_ADD1, sep="\t", low_memory=False)
    return pd.read_csv(SPECIES[species]["atlas"], low_memory=False)


def bin_table(df, bin_w=2.0, offset=0.0, mw_col="mw_kda"):
    """Rebuild the bin table from the protein-level atlas (marker and signalling flags, family lists).

    N = proteins in the bin, M = marker proteins, S = signalling-prefix proteins,
    F = number of distinct family names in the bin (as computed by the released code),
    Ftag = proteins carrying at least one family tag (the quantity the submitted manuscript text described as F).
    Returns the bin table and the per-protein frame.
    """
    d = pd.DataFrame({
        "mw": df[mw_col].to_numpy(float),
        "marker": df["is_marker"].astype(str).str.lower().isin(["true", "1"]).to_numpy(),
        "sig": df["is_signaling_prefix"].astype(str).str.lower().isin(["true", "1"]).to_numpy(),
        "fam": df["families"].fillna("").astype(str).to_numpy(),
    })
    d["bin"] = np.floor((d["mw"] - offset) / bin_w).astype(int)
    rows = []
    for b, g in d.groupby("bin"):
        fams = set()
        for s in g["fam"]:
            fams.update(x.strip() for x in s.split(";") if x.strip())
        rows.append(dict(bin=b, start=b * bin_w + offset, end=(b + 1) * bin_w + offset, N=len(g), M=int(g["marker"].sum()),
                         S=int(g["sig"].sum()), F=len(fams), Ftag=int((g["fam"] != "").sum())))
    t = pd.DataFrame(rows).sort_values("bin").reset_index(drop=True)
    return t, d


def score(t, w=CODE_W):
    return (w["density"] * np.minimum(t["N"], w["cap"]) + w["marker"] * t["M"] + w["signaling"] * t["S"] + w["family"] * t["F"])


def classify(scores, hi_q=0.90, el_q=0.75):
    s = pd.Series(np.asarray(scores, float))
    q_hi, q_el = s.quantile(hi_q), s.quantile(el_q)   # pandas default (linear interpolation), as in the released code
    return np.where(s >= q_hi, "high", np.where(s >= q_el, "elevated", "routine"))
