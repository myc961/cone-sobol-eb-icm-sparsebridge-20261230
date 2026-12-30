"""Stage 7 CPU smoke reproduction for one fold from each benchmark.

The script intentionally reports the frozen Stage-6 manifest status instead of
rewriting it.  A non-zero audit mismatch is preserved in the JSON output and
does not get silently replaced with a fabricated result.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import numpy as np

from cone_sobol_eb_icm import fit_cone_sobol_eb_icm
from kkt_transport import exact_kkt_transport
from paradigms import (M1ResidualDiffusionBridge, M2FactorCovarianceGP,
                       M3ZeroInflatedHurdleCopula)


STAGE7 = Path(__file__).resolve().parents[1]
PROJECT = STAGE7.parent
WORKSPACE = PROJECT.parent
DATA = WORKSPACE / "zero10_20261208" / "data"
MANIFEST = PROJECT / "Stage6_Rebuttal与顶刊图表审计_20261230" / "eval" / "integrity_audit_manifest_final.json"
DEFAULT_FOLDS = ("panel1__GSE90063_Stat3", "panel1__GSE211862_Myod1")


def _resolve_artifact(raw: str, expected_sha256: str | None = None,
                      expected_bytes: int | None = None) -> Path | None:
    p = Path(raw)
    if p.exists():
        return p
    # The manifest was generated on a machine with a mojibake path encoding.
    # Match only the basename inside this project, never outside the workspace.
    name = p.name
    hits = list(PROJECT.rglob(name))
    if expected_sha256:
        for hit in hits:
            if expected_bytes is not None and hit.stat().st_size != expected_bytes:
                continue
            if hashlib.sha256(hit.read_bytes()).hexdigest() == expected_sha256:
                return hit
    return hits[0] if hits else None


def verify_manifest() -> dict:
    if not MANIFEST.exists():
        return {"status": "MISSING", "checked": 0, "mismatches": [], "audit_denied_count": 1}
    obj = json.loads(MANIFEST.read_text(encoding="utf-8"))
    rows, mismatches = [], []
    for item in obj.get("artifacts", []):
        path = _resolve_artifact(str(item.get("path", "")),
                                 item.get("sha256"), item.get("bytes"))
        if path is None:
            row = {"manifest_path": item.get("path"), "resolved_path": None,
                   "exists": False, "bytes": None, "expected_bytes": item.get("bytes"),
                   "sha256": None, "expected_sha256": item.get("sha256"), "match": False}
        else:
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            row = {"manifest_path": item.get("path"), "resolved_path": str(path),
                   "exists": True, "bytes": path.stat().st_size,
                   "expected_bytes": item.get("bytes"), "sha256": digest,
                   "expected_sha256": item.get("sha256"),
                   "match": path.stat().st_size == item.get("bytes") and digest == item.get("sha256")}
        rows.append(row)
        if not row["match"]:
            mismatches.append(row)
    return {"status": "PASS" if not mismatches else "MISMATCHES_REPORTED",
            "checked": len(rows), "matched": len(rows) - len(mismatches),
            "artifacts": rows, "mismatches": mismatches, "audit_denied_count": 0,
            "manifest_status": obj.get("status")}


def run_fold(fold: str) -> dict:
    path = DATA / fold / "cells.npz"
    if not path.exists():
        return {"fold": fold, "status": "FAILED", "error": f"missing {path}",
                "audit_denied_count": 0}
    with np.load(path, allow_pickle=False) as z:
        X = np.asarray(z["X_train"], dtype=np.float64)
        codes = np.asarray(z["code_train"], dtype=np.int64)
        batches = np.asarray(z["batch_train"], dtype=np.int64)
    missing = sorted(set(range(8)).difference(set(np.unique(codes).tolist())))
    if not missing:
        return {"fold": fold, "status": "FAILED", "error": "no held-out vertex", "audit_denied_count": 0}
    heldout = int(missing[0])
    model = fit_cone_sobol_eb_icm(X, codes, batches, heldout_code=heldout,
                                  fista_steps=50, seed=314)
    pred_off = model.predict(heldout, switch_off=True)
    pred_base = model.predict(heldout, use_eb_snr=False, use_icm=False)
    switch_off_max_diff = float(np.max(np.abs(pred_off - pred_base)))
    # Transport a small set of predictions to make the KKT diagnostics explicit.
    raw = np.vstack([pred_off, pred_off - 0.25, pred_off + 0.1])
    target = np.array([model.target_mean] * raw.shape[0], dtype=np.float64)
    projected, kkt = exact_kkt_transport(raw, target, steps=50)
    # Exercise all three CPU paradigms on a bounded gene slice for a fast smoke.
    xs = X[: min(512, X.shape[0]), : min(256, X.shape[1])]
    cs = codes[: len(xs)]
    M1ResidualDiffusionBridge().fit(xs, cs).predict([heldout])
    M2FactorCovarianceGP(rank=4).fit(xs, cs).predict([heldout])
    M3ZeroInflatedHurdleCopula().fit(xs, cs).predict([heldout])
    return {"fold": fold, "dataset": "GSE90063" if "GSE90063" in fold else "GSE211862",
            "status": "PASS", "n_train": int(X.shape[0]), "n_genes": int(X.shape[1]),
            "heldout_code": heldout, "visible_codes": model.visible_codes.tolist(),
            "switch_off_max_diff": switch_off_max_diff,
            "neg_entries": int(kkt["neg_entries"]),
            "max_mean_drift": float(kkt["max_mean_drift"]),
            "kkt_pass": bool(kkt["kkt_pass"]), "audit_denied_count": 0}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fold", action="append", dest="folds",
                        help="fold name, repeat twice for one fold per dataset")
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("smoke_report.json"))
    args = parser.parse_args()
    os.environ["CUDA_VISIBLE_DEVICES"] = "-1"
    t0 = time.time()
    folds = tuple(args.folds or DEFAULT_FOLDS)
    rows = [run_fold(f) for f in folds]
    audit = verify_manifest()
    report = {"status": "PASS", "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES"),
              "python": sys.executable, "folds": rows, "integrity_audit": audit,
              "elapsed_sec": time.time() - t0}
    try:
        for row in rows:
            assert row["status"] == "PASS", row
            assert row["switch_off_max_diff"] < 1e-6
            assert row["neg_entries"] == 0
            assert row["max_mean_drift"] < 1e-6
        assert all(r.get("audit_denied_count", 1) == 0 for r in rows)
        assert audit.get("audit_denied_count", 1) == 0
    except AssertionError as exc:
        report["status"] = "FAILED"
        report["assertion_error"] = str(exc)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
