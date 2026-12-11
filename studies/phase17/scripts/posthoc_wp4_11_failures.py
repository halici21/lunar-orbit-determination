"""WP4.11, exploratory (written after the confirmation result was seen; it changes no label).

1. Failed runs: how far is the returned estimate from the REF solution, in REF formal sigmas?
   d = sqrt((x - x_ref)' P_ref^-1 (x - x_ref)) in orbit-frame coordinates (m, m/s scaled inside).
2. 24 h arc: in which directions of the claimed covariance is the SR-UKF optimistic?

Input: the local checkpoints of the confirmation run (``outputs/wp4_11/confirmation_300_*``), because
the committed npz does not hold the covariances. Usage: python <this file> <checkpoint folder>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

OUTPUT = Path(__file__).resolve().parents[1] / "results" / "wp4_11_posthoc_failures.json"
AT_SOLUTION_SIGMA, SAME_BASIN_SIGMA = 0.05, 1.0      # first value: V1 of the predeclaration; second: descriptive
CELLS = [f"C{i}" for i in range(15)]


def mahalanobis(delta: NDArray[np.float64], covariance: NDArray[np.float64]) -> float:
    s = np.sqrt(np.diag(covariance))
    return float(np.linalg.norm(np.linalg.solve(np.linalg.cholesky(covariance / np.outer(s, s)), delta / s)))


def failed_runs(a: dict[str, NDArray], name: str) -> dict[str, float | int]:
    ok = a[f"{name}/ok"].astype(bool)
    apart = np.array([mahalanobis(x - r, p) for x, r, p in zip(
        a[f"{name}/error_orbit"], a["REF/error_orbit"], a["REF/covariance_orbit"])])
    bad, r = apart[~ok], a[f"{name}/nees"] / 6.0
    return {"failed": int(bad.size), "at_solution": int(np.sum(bad <= AT_SOLUTION_SIGMA)),
            "within_1_sigma": int(np.sum((bad > AT_SOLUTION_SIGMA) & (bad <= SAME_BASIN_SIGMA))),
            "beyond_1_sigma": int(np.sum(bad > SAME_BASIN_SIGMA)), "failed_max_sigma": float(bad.max()),
            "converged_max_sigma": float(apart[ok].max()), "r_mean_all_trials": float(r.mean()),
            "r_standard_error_all_trials": float(r.std(ddof=1) / np.sqrt(r.size))}


def claimed_directions(a: dict[str, NDArray], name: str) -> dict[str, list[float]]:
    """Actual over claimed error variance along the eigenvectors of the mean scaled REF covariance."""
    scale = np.sqrt(np.mean([np.diag(p) for p in a["REF/covariance_orbit"]], axis=0))
    _, v = np.linalg.eigh(np.mean(a["REF/covariance_orbit"], axis=0) / np.outer(scale, scale))
    actual = np.mean(((a[f"{name}/error_orbit"] / scale) @ v) ** 2, axis=0)
    claimed = np.diag(v.T @ (np.mean(a[f"{name}/covariance_orbit"], axis=0) / np.outer(scale, scale)) @ v)
    return {"claimed_sigma": np.sqrt(claimed).tolist(), "actual_rms": np.sqrt(actual).tolist(),
            "variance_ratio": (actual / claimed).tolist()}


def main() -> None:
    folder = Path(sys.argv[1])
    out: dict[str, object] = {"id": "WP4.11_POSTHOC_FAILURES", "status": "exploratory", "checkpoints": folder.name,
                              "failed_runs": {}, "directions_24h": {}}
    for cell in CELLS:
        with np.load(folder / f"{cell}.npz") as z:
            a = {k: z[k] for k in z.files}
        for name in ("IEKS", "BLS_LM", "BLS_LM_NIELSEN"):
            if f"{name}/ok" in a and not a[f"{name}/ok"].all():
                out["failed_runs"][f"{cell}/{name}"] = failed_runs(a, name)
        if cell == "C6":
            out["directions_24h"] = {name: claimed_directions(a, name) for name in ("REF", "EKF", "SRUKF")}
    OUTPUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
