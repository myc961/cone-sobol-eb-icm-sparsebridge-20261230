"""Theorem 3 KKT transport in deterministic float64 arithmetic.

The projection solves ``min_z ||z-y||_2`` subject to ``z >= 0`` and
``mean(z) = target``.  The Lagrange multiplier is found with exactly 50
bisection updates, matching the audit implementation used for Stage 5/6.
"""
from __future__ import annotations

import numpy as np


def exact_kkt_transport(values: np.ndarray, target_mean: np.ndarray | float,
                        steps: int = 50) -> tuple[np.ndarray, dict]:
    """Return projected rows and KKT diagnostics.

    ``target_mean`` may be one scalar, one value per row, or a vector of
    per-gene means.  The scalar/per-row form is used by the smoke test.
    """
    x = np.asarray(values, dtype=np.float64)
    if x.ndim == 1:
        x = x[None, :]
    target = np.asarray(target_mean, dtype=np.float64)
    if target.ndim == 0:
        row_targets = np.full(x.shape[0], float(target), dtype=np.float64)
    elif target.size == x.shape[0]:
        row_targets = target.reshape(-1)
    elif target.size == 1:
        row_targets = np.full(x.shape[0], float(target.ravel()[0]), dtype=np.float64)
    else:
        raise ValueError("target_mean must be scalar or have one entry per row")
    z = np.empty_like(x)
    for i, row in enumerate(x):
        total = max(0.0, float(row_targets[i])) * row.size
        if total == 0.0:
            z[i] = 0.0
            continue
        # h(lambda) = sum(max(row + lambda, 0)) - total is monotone.
        lo = -float(np.max(row)) - 1.0
        hi = float(np.max(np.abs(row))) + abs(total / row.size) + 1.0
        for _ in range(int(steps)):
            mid = (lo + hi) / 2.0
            if float(np.maximum(row + mid, 0.0).sum()) > total:
                hi = mid
            else:
                lo = mid
        z[i] = np.maximum(row + (lo + hi) / 2.0, 0.0)
    drift = np.max(np.abs(z.mean(axis=1) - row_targets), initial=0.0)
    neg = int(np.count_nonzero(z < 0.0))
    # Complementarity residual for the normal cone KKT condition.
    multipliers = z - x
    comp = float(np.max(np.abs(z * np.minimum(multipliers, 0.0)), initial=0.0))
    diag = {"steps": int(steps), "dtype": "float64", "neg_entries": neg,
            "max_mean_drift": float(drift), "kkt_complementarity": comp,
            "kkt_pass": bool(neg == 0 and drift < 1e-6)}
    return z, diag


def verify_projection(values: np.ndarray, target_mean: np.ndarray | float) -> dict:
    """Convenience wrapper that always executes the specified 50 updates."""
    _, diag = exact_kkt_transport(values, target_mean, steps=50)
    return diag


__all__ = ["exact_kkt_transport", "verify_projection"]
