"""Protein-level contextual audit-burden index (Eq. 9-10 of the manuscript), re-implemented and checked against the released tool."""
from wbr_engine import *
from fastgauss import GaussSmoother

def annotation_arrays(df):
    marker = df["is_marker"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    sig = df["is_signaling_prefix"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    fams = [[x.strip() for x in str(s).split(";") if x.strip()] if isinstance(s, str) else [] for s in df["families"]]
    names = sorted({f for l in fams for f in l}); bit = {n: i for i, n in enumerate(names)}
    mask = np.array([sum(1 << bit[f] for f in set(l)) for l in fams], dtype=np.int64)
    nfam = np.array([len(set(l)) for l in fams], dtype=float)
    return marker, sig, mask, nfam, names

def make_grid(masses, step=0.25):
    """Mass grid from 0 to the largest protein mass (e.g. 3,816 kDa, not 300 kDa), as in the released tool."""
    return np.arange(0, float(np.nanmax(masses)) + step, step)

def protein_pct(v, ref):
    rs = np.sort(ref); less = np.searchsorted(rs, v, side="left"); eq = np.searchsorted(rs, v, side="right") - less
    return np.where(v > 0, (less + 0.5 * eq) / len(rs), 0.0)

def context_percentiles(gs, masses, marker, sig, nfam, grid=None):
    """Protein-level marker, signalling and family context percentiles as in the released tool (percentile of each value against the 0.25-kDa grid)."""
    grid = make_grid(masses) if grid is None else grid
    pcts = []
    for f in (marker.astype(float), sig.astype(float), nfam):
        cur = gs.smooth(f); gv = gs.at(cur, grid); pv = gs.at(cur, masses)
        gv[gv < 1e-6] = 0.0; pv[pv < 1e-6] = 0.0     # remove FFT round-off; genuine positive values are >= exp(-8) = 3.4e-4 because of the 4-sigma cutoff
        pcts.append(protein_pct(pv, gv))
    return pcts

def burden(amb, pcts, w=(1, 1, 1, 1)):
    w = np.array(w, float) / sum(w); return w[0] * amb + w[1] * pcts[0] + w[2] * pcts[1] + w[3] * pcts[2]
