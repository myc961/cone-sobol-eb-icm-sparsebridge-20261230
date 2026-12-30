"""CPU reference implementation for Theorem 2.

The estimator keeps the seven visible Boolean-hypercube vertices, fits the
Sobol main/interaction design with joint FISTA, and applies EB-SNR/ICM as a
shrinkage step.  The final cell means are always transported to the
non-negative cone.  Only NumPy is required so this file is suitable for an
audit or a small reproducibility run.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np


def bits(codes: np.ndarray) -> np.ndarray:
    c = np.asarray(codes, dtype=np.int64).reshape(-1)
    return np.stack([(c >> j) & 1 for j in range(3)], axis=1).astype(np.float64)


def sobol_design(codes: np.ndarray, interactions: bool = True) -> np.ndarray:
    """Return intercept, three main effects and optional Sobol interactions."""
    b = bits(codes)
    cols = [np.ones(len(b), dtype=np.float64), b[:, 0], b[:, 1], b[:, 2]]
    if interactions:
        cols += [b[:, 0] * b[:, 1], b[:, 0] * b[:, 2], b[:, 1] * b[:, 2],
                 b[:, 0] * b[:, 1] * b[:, 2]]
    return np.column_stack(cols)


def aggregate_cells(X: np.ndarray, codes: np.ndarray, batches: np.ndarray | None = None):
    """Aggregate cells by perturbation code and return means and counts.

    Batch labels are accepted for API compatibility.  Equal condition means
    are used here so that a fold can be reproduced without fitting a neural
    network or reading hidden test labels.
    """
    X = np.asarray(X, dtype=np.float64)
    codes = np.asarray(codes, dtype=np.int64)
    present = np.array(sorted(np.unique(codes)), dtype=np.int64)
    means = np.vstack([X[codes == c].mean(axis=0) for c in present])
    counts = np.array([(codes == c).sum() for c in present], dtype=np.int64)
    return means, present, counts


def _soft_threshold(x: np.ndarray, t: float) -> np.ndarray:
    return np.sign(x) * np.maximum(np.abs(x) - t, 0.0)


def _fista(M: np.ndarray, Y: np.ndarray, weights: np.ndarray,
           lam: float, steps: int) -> np.ndarray:
    """Joint FISTA over all genes with a fixed, deterministic step size."""
    W = np.asarray(weights, dtype=np.float64).reshape(-1, 1)
    H = M.T @ (W * M)
    L = float(np.linalg.eigvalsh(H).max()) + 1e-12
    B = np.linalg.solve(H + 1e-8 * np.eye(M.shape[1]), M.T @ (W * Y))
    Z = B.copy()
    t = 1.0
    for _ in range(int(steps)):
        grad = M.T @ (W * (M @ Z - Y))
        nxt = Z - grad / L
        # Preserve the intercept and shrink only Sobol effects.
        nxt[1:] = _soft_threshold(nxt[1:], lam / L)
        nt = (1.0 + np.sqrt(1.0 + 4.0 * t * t)) / 2.0
        Z = nxt + ((t - 1.0) / nt) * (nxt - B)
        B, t = nxt, nt
    return B


def cone_transport(Y: np.ndarray, target_mean: np.ndarray | float) -> np.ndarray:
    """Project each row into the non-negative cone at an exact target mean."""
    Y = np.asarray(Y, dtype=np.float64)
    target = np.maximum(np.asarray(target_mean, dtype=np.float64), 0.0)
    if target.ndim == 0:
        target = np.full(Y.shape[0], float(target), dtype=np.float64)
    if target.size == 1:
        target = np.full(Y.shape[0], float(target.ravel()[0]), dtype=np.float64)
    out = np.empty_like(Y)
    for i, row in enumerate(Y):
        total = float(target[i]) * row.size
        if total <= 0.0:
            out[i] = 0.0
            continue
        lo = -float(np.max(row)) - 1.0
        hi = float(np.max(np.abs(row))) + abs(total / row.size) + 1.0
        for _ in range(50):
            mid = (lo + hi) / 2.0
            if float(np.maximum(row + mid, 0.0).sum()) > total:
                hi = mid
            else:
                lo = mid
        out[i] = np.maximum(row + (lo + hi) / 2.0, 0.0)
    return out


@dataclass
class ConeSobolEBICM:
    heldout_code: int
    intercept: np.ndarray
    coefficients: np.ndarray
    residual_basis: np.ndarray
    target_mean: float
    visible_codes: np.ndarray

    def predict(self, codes: np.ndarray | int, *, use_eb_snr: bool = True,
                use_icm: bool = True, switch_off: bool = False) -> np.ndarray:
        c = np.asarray(codes, dtype=np.int64).reshape(-1)
        M = sobol_design(c)
        base = M @ self.coefficients
        if switch_off:
            use_eb_snr = use_icm = False
        if use_eb_snr:
            # EB-SNR shrinkage is data-derived and bounded in [0, 1].
            shrink = min(1.0, self.residual_basis.shape[0] /
                         max(1.0, float(self.coefficients.shape[1])))
            base = self.intercept[None, :] + shrink * (base - self.intercept[None, :])
        if use_icm and self.residual_basis.size:
            base = base + 0.05 * (base @ self.residual_basis.T @ self.residual_basis)
        return cone_transport(base, self.target_mean)


def fit_cone_sobol_eb_icm(X: np.ndarray, codes: np.ndarray,
                          batches: np.ndarray | None = None, *,
                          heldout_code: int | None = None,
                          lam: float = 1e-3, fista_steps: int = 50,
                          seed: int = 0) -> ConeSobolEBICM:
    """Fit Theorem-2 reference model on visible vertices only."""
    Y, present, counts = aggregate_cells(X, codes, batches)
    if heldout_code is None:
        missing = sorted(set(range(8)).difference(set(present.tolist())))
        heldout_code = int(missing[0]) if missing else 1
    keep = present != heldout_code
    visible = present[keep]
    Yv, nv = Y[keep], counts[keep]
    M = sobol_design(visible)
    w = 1.0 / np.sqrt(np.maximum(nv.astype(np.float64), 4.0))
    B = _fista(M, Yv, w, float(lam), int(fista_steps))
    # Condition means are the cone target.  This is fixed before prediction.
    target = float(np.mean(Yv[visible == 0][0])) if np.any(visible == 0) else float(np.mean(Yv))
    residual = Yv - M @ B
    if residual.shape[0] > 1:
        _, _, vt = np.linalg.svd(residual - residual.mean(0), full_matrices=False)
        basis = vt[: min(8, vt.shape[0])]
    else:
        basis = np.zeros((0, Yv.shape[1]), dtype=np.float64)
    return ConeSobolEBICM(int(heldout_code), B[0].copy(), B, basis, target, visible)


__all__ = ["ConeSobolEBICM", "aggregate_cells", "bits", "cone_transport",
           "fit_cone_sobol_eb_icm", "sobol_design"]
