"""Gaussian smoothing of protein annotations along the mass axis by histogram convolution (used only for permutation tests).

Checked against the released gaussian_weighted_feature_for_centers() in 02_annotation_contribution.py (validation block there)."""
import numpy as np
from scipy.signal import fftconvolve

class GaussSmoother:
    def __init__(self, masses, sigma=1.0, cutoff=4.0, cell=0.02, max_mw=None):
        self.masses = np.asarray(masses, float); self.sigma = sigma; self.cell = cell
        self.max_mw = max_mw or (self.masses.max() + cutoff * sigma + 1)
        self.n = int(np.ceil(self.max_mw / cell)) + 1
        self.idx = np.minimum(np.rint(self.masses / cell).astype(int), self.n - 1)   # nearest cell
        half = int(np.ceil(cutoff * sigma / cell)); x = np.arange(-half, half + 1) * cell
        self.kernel = np.exp(-0.5 * (x / sigma) ** 2)
        self.axis = np.arange(self.n) * cell
    def smooth(self, feature):
        """Smooth a feature of shape (n_proteins,) or (n_proteins, k); returns the curve(s) on the fine mass axis."""
        f = np.asarray(feature, float); squeeze = f.ndim == 1
        if squeeze: f = f[:, None]
        out = np.empty((self.n, f.shape[1]))
        for j in range(f.shape[1]):
            h = np.bincount(self.idx, weights=f[:, j], minlength=self.n)
            out[:, j] = fftconvolve(h, self.kernel, mode="same")
        return out[:, 0] if squeeze else out
    def at(self, curve, points):
        points = np.asarray(points, float)
        if curve.ndim == 1: return np.interp(points, self.axis, curve)
        return np.stack([np.interp(points, self.axis, curve[:, j]) for j in range(curve.shape[1])], axis=1)
