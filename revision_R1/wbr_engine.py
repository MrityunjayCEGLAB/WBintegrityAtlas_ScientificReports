"""Core numerical routines shared by the analysis scripts.

Where possible the released functions of the GitHub tool (wb_mw_auditability.py, wb_integrity_atlas_externalized.py) are
imported unchanged, so that every reported number comes from the same code that produced the original atlas.
"""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
from common import *

def _load(path, name):
    # import a module from a file path under the given name
    spec = importlib.util.spec_from_file_location(name, str(path)); m = importlib.util.module_from_spec(spec); sys.modules[name] = m
    spec.loader.exec_module(m); return m

GHM = _load(GH / "wb_mw_auditability.py", "wb_mw_auditability_released")
ATL = None   # the atlas module is loaded on first use
def atlas_module():
    global ATL
    if ATL is None:
        sys.path.insert(0, str(GH)); ATL = _load(GH / "wb_integrity_atlas_externalized.py", "wb_atlas_released")
    return ATL

def ecn_at(centers, masses, sigma=1.0, cutoff=4.0):
    """Effective candidate number exp(H) with Gaussian MW-compatibility weights (identical to the released function)."""
    _, _, neff, _ = GHM.gaussian_metrics_for_centers(np.asarray(centers, float), np.asarray(masses, float), sigma, cutoff)
    return neff

def grid_landscape(masses, sigma=1.0, step=0.25, max_mw=300.0, cutoff=4.0):
    g = np.arange(0, max_mw + step, step)
    return g, ecn_at(g, masses, sigma, cutoff)

def high_region(g, e, frac=0.8, lo=3.0, hi=200.0):
    """Contiguous MW interval around the maximum where ECN >= frac * max (searched within lo..hi kDa)."""
    m = (g >= lo) & (g <= hi); gg, ee = g[m], e[m]
    i = int(np.argmax(ee)); thr = frac * ee[i]
    a = i
    while a > 0 and ee[a - 1] >= thr: a -= 1
    b = i
    while b < len(ee) - 1 and ee[b + 1] >= thr: b += 1
    return float(gg[i]), float(gg[a]), float(gg[b]), float(ee[i])

def jaccard(a, b):
    a, b = set(a), set(b); return len(a & b) / max(len(a | b), 1)

def cohen_kappa(x, y):
    x, y = np.asarray(x), np.asarray(y); labs = sorted(set(x) | set(y))
    po = np.mean(x == y); pe = sum(np.mean(x == l) * np.mean(y == l) for l in labs)
    return (po - pe) / (1 - pe) if pe < 1 else 1.0
