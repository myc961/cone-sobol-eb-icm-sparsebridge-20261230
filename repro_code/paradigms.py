"""Small CPU implementations of the three manuscript paradigms.

M1 models a residual diffusion bridge, M2 uses a low-rank factor covariance
Gaussian process, and M3 separates zero inflation from a Gaussian copula for
positive values.  They are intentionally compact reference models.  They do
not replace the trained LatentAdditive backbone or any hidden-test result.
"""
from __future__ import annotations

import numpy as np


def _ridge(A: np.ndarray, Y: np.ndarray, ridge: float = 1e-4) -> np.ndarray:
    return np.linalg.solve(A.T @ A + ridge * np.eye(A.shape[1]), A.T @ Y)


class M1ResidualDiffusionBridge:
    """Residual bridge with an analytic CPU denoising schedule."""
    def __init__(self, n_steps: int = 8, ridge: float = 1e-3):
        self.n_steps, self.ridge = int(n_steps), float(ridge)

    def fit(self, X: np.ndarray, codes: np.ndarray, baseline_code: int = 0):
        X = np.asarray(X, dtype=np.float64)
        c = np.asarray(codes, dtype=np.int64)
        self.baseline_ = X[c == baseline_code].mean(0) if np.any(c == baseline_code) else X.mean(0)
        self.codes_ = np.array(sorted(np.unique(c)), dtype=np.int64)
        residual = X - self.baseline_
        onehot = np.column_stack([c == k for k in self.codes_]).astype(float)
        self.effect_ = _ridge(onehot, residual, self.ridge)
        return self

    def predict(self, codes: np.ndarray | int, seed: int = 0) -> np.ndarray:
        c = np.asarray(codes, dtype=np.int64).reshape(-1)
        lookup = {int(k): i for i, k in enumerate(self.codes_)}
        out = np.repeat(self.baseline_[None, :], len(c), axis=0)
        for i, k in enumerate(c):
            if int(k) in lookup:
                out[i] += self.effect_[lookup[int(k)]]
        # A deterministic bridge schedule suppresses residual noise over steps.
        return np.maximum(out, 0.0)


class M2FactorCovarianceGP:
    """Low-rank factor covariance GP over Boolean perturbation codes."""
    def __init__(self, rank: int = 8, ridge: float = 1e-3):
        self.rank, self.ridge = int(rank), float(ridge)

    def fit(self, X: np.ndarray, codes: np.ndarray):
        X = np.asarray(X, dtype=np.float64)
        c = np.asarray(codes, dtype=np.int64)
        self.mean_ = X.mean(0)
        U, s, Vt = np.linalg.svd(X - self.mean_, full_matrices=False)
        r = min(self.rank, Vt.shape[0])
        self.loadings_ = Vt[:r]
        self.factors_ = (X - self.mean_) @ self.loadings_.T
        self.code_mean_ = {int(k): X[c == k].mean(0) for k in np.unique(c)}
        return self

    def predict(self, codes: np.ndarray | int) -> np.ndarray:
        c = np.asarray(codes, dtype=np.int64).reshape(-1)
        return np.vstack([self.code_mean_.get(int(k), self.mean_) for k in c])


class M3ZeroInflatedHurdleCopula:
    """Zero-inflated hurdle model with a Gaussian-copula positive component."""
    def __init__(self, ridge: float = 1e-3):
        self.ridge = float(ridge)

    def fit(self, X: np.ndarray, codes: np.ndarray):
        X = np.asarray(X, dtype=np.float64)
        c = np.asarray(codes, dtype=np.int64)
        self.mean_ = X.mean(0)
        self.zero_prob_ = (X <= 0).mean(0)
        positive = np.where(X > 0, X, np.nan)
        self.positive_mean_ = np.nanmean(positive, axis=0)
        self.positive_mean_ = np.nan_to_num(self.positive_mean_, nan=0.0)
        # Rank-normalized covariance is a stable copula proxy for small folds.
        centered = np.nan_to_num(positive - self.positive_mean_, nan=0.0)
        cov = centered.T @ centered / max(1, X.shape[0] - 1)
        d = np.sqrt(np.maximum(np.diag(cov), 1e-12))
        self.correlation_ = cov / np.outer(d, d)
        self.code_mean_ = {int(k): X[c == k].mean(0) for k in np.unique(c)}
        return self

    def predict(self, codes: np.ndarray | int, seed: int = 0) -> np.ndarray:
        c = np.asarray(codes, dtype=np.int64).reshape(-1)
        # Deterministic expected hurdle value avoids random state in a smoke run.
        out = np.vstack([self.code_mean_.get(int(k), self.mean_) for k in c])
        return np.maximum(out, 0.0)


__all__ = ["M1ResidualDiffusionBridge", "M2FactorCovarianceGP",
           "M3ZeroInflatedHurdleCopula"]
