"""EU M8 study: information spectrum of the D25 K_SRP problem, chi-square tail accuracy, guard-branch record.

Predeclaration: ``studies/phase17/configs/eu_m8_information_spectrum_predeclaration.json``; the gate run needs
``APPROVED_BY_OWNER`` and a clean commit. Gates: G1 spectrum posterior vs the exact rational covariance (limit
eps * kappa(M)); G2 unit invariance of the singular values (10 n eps); G3 tail accuracy against the mpmath fixture
``tests/fixtures/tail_reference.json``; G4 guard record (``tests/test_guard_boundaries.py`` gives the recorded classes:
no failure, no XPASS). Hypotheses H1 (K is the only prior-dominated direction when its prior sd is K_TRUE) and H2
(``chi_square_nis_gate`` first refuses between 8.2 and 8.4 sigma). Needs SPICE kernels and GL1800F + GRGM1200A
(``LUNAR_OD_GRAVITY_ROOT``). No randomness except the AR series of the report-only Ljung-Box rows (seed 20261219).

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m8_information_spectrum.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from phase17_r1cov_core import exact_cov_to_float, exact_covariance  # noqa: E402

from lunar_od.diagnostics import ljung_box_test  # noqa: E402
from lunar_od.filters import chi_square_nis_gate  # noqa: E402
from lunar_od.information_spectrum import information_spectrum  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from lunar_od.tail_probability import chi2_log_sf, chi2_quantile_from_sigma  # noqa: E402
from tests.test_information_spectrum_k_srp import K_PRIORS, STATE_PRIORS, _prior_sd, build_design  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m8_information_spectrum_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m8_information_spectrum.json"
REFERENCE = ROOT / "tests" / "fixtures" / "tail_reference.json"
EPS = float(np.finfo(float).eps)
G2_LIMIT = 10 * 7 * EPS
G3_SF, G3_LOG_SF, G3_QUANTILE = 1e-13, 1e-10, 1e-13
SEED = 20261219
UNITS = {"K_x1e-3": np.r_[np.ones(6), 1e-3], "K_x1e3": np.r_[np.ones(6), 1e3], "position_km": np.r_[np.full(3, 1e-3),
                                                                                                    np.ones(4)]}


def spectrum_cases(h, w):
    cases = {}
    for state in STATE_PRIORS:
        for k_sd in K_PRIORS:
            sd = _prior_sd(state, k_sd)
            s = information_spectrum(h, w, np.diag(sd))
            exact = exact_cov_to_float(exact_covariance(h, w, np.diag(1.0 / sd**2))[0])
            diag = np.diag(exact)
            sd_err = float(np.max(np.abs(np.sqrt(np.diag(s.posterior_covariance) / diag) - 1.0)))
            full_err = float(np.max(np.abs(s.posterior_covariance - exact) / np.sqrt(np.outer(diag, diag))))
            unit_err = {name: float(np.max(np.abs(information_spectrum(h / u, w, np.diag(u * sd)).singular_values
                                                  / s.singular_values - 1.0))) for name, u in UNITS.items()}
            k_mode = int(np.argmax(np.abs(s.whitened_directions[6, :])))
            cases[f"state_{state[0]:g}m_{state[1]:g}mps_K_{k_sd:g}"] = {
                "singular_values": s.singular_values.tolist(), "condition_number": s.condition_number,
                "data_dominant_count": s.data_dominant_count, "posterior_to_prior_sd": s.posterior_to_prior_sd.tolist(),
                "posterior_sd": np.sqrt(np.diag(s.posterior_covariance)).tolist(),
                "parameter_directions": s.parameter_directions.tolist(),
                "K_mode": {"index": k_mode, "abs_K_component": float(abs(s.whitened_directions[6, k_mode])),
                           "singular_value": float(s.singular_values[k_mode])},
                "G1": {"sd_error": sd_err, "full_error": full_err, "limit": EPS * s.condition_number,
                       "pass": max(sd_err, full_err) <= EPS * s.condition_number},
                "G2": {"max_rel_change": unit_err, "limit": G2_LIMIT, "pass": max(unit_err.values()) <= G2_LIMIT}}
    return cases


def tail_gate():
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    sf_err = max(abs(chi2.sf(float(r["x"]), r["dof"]) / float(r["sf"]) - 1.0)
                 for r in ref["survival"] if float(r["sf"]) >= 1e-300)
    log_err = max(abs(chi2_log_sf(float(r["x"]), r["dof"]) - float(r["log_sf"])) for r in ref["survival"])
    q_err = max(abs(chi2_quantile_from_sigma(r["dof"], float(r["sigma"])) / float(r["quantile"]) - 1.0)
                for r in ref["quantile_from_sigma"])
    underflow = sum(1 for r in ref["survival"] if chi2.sf(float(r["x"]), r["dof"]) == 0.0)
    return {"chi2_sf_max_rel_error": sf_err, "chi2_log_sf_max_abs_error": log_err,
            "chi2_quantile_from_sigma_max_rel_error": q_err, "points_where_chi2_sf_is_zero": underflow,
            "reference_mpmath": ref["mpmath"], "limits": [G3_SF, G3_LOG_SF, G3_QUANTILE],
            "pass": sf_err <= G3_SF and log_err <= G3_LOG_SF and q_err <= G3_QUANTILE}, ref


def nis_gate_rows(ref):
    errors = {}
    for r in ref["quantile_from_sigma"]:
        sigma = float(r["sigma"])
        if r["dof"] in (1, 2, 3, 6) and sigma <= 8.0:
            errors[f"{r['dof']}_{sigma:g}"] = abs(chi_square_nis_gate(r["dof"], sigma=sigma) / float(r["quantile"]) - 1)
    first_refusal = {}
    for dim in (1, 2, 3, 6):
        for sigma in np.round(np.arange(8.0, 9.0001, 0.01), 2):
            try:
                chi_square_nis_gate(dim, sigma=float(sigma))
            except ValueError:
                first_refusal[str(dim)] = float(sigma)
                break
    return errors, first_refusal


def ljung_box_rows():
    rng = np.random.default_rng(SEED)
    rows = {}
    for n, phi in ((200, 0.0), (200, 0.9), (2000, 0.99), (20000, 0.999)):
        e = rng.standard_normal(n)
        x = np.zeros(n)
        for i in range(n):
            x[i] = (phi * x[i - 1] if i else 0.0) + e[i]
        r = ljung_box_test(x)
        rows[f"n{n}_phi{phi:g}"] = {"Q": r.statistic, "dof": r.dof, "p_value": r.p_value,
                                    "scipy_logsf": float(chi2.logsf(r.statistic, r.dof)),
                                    "chi2_log_sf": chi2_log_sf(r.statistic, r.dof)}
    return rows


def guard_record():
    run = subprocess.run([sys.executable, "-m", "pytest", "tests/test_guard_boundaries.py", "-rxX",
                          "-p", "no:cacheprovider", "-p", "no:randomly"], cwd=ROOT, capture_output=True, text=True)
    tail = run.stdout.strip().splitlines()
    # the project configuration is quiet: without -q the tally line ("N passed, M xfailed ...") is printed
    summary = next((line.strip("= ") for line in reversed(tail) if " passed" in line or " failed" in line), "")
    xfailed = [line.split(" - ")[0].removeprefix("XFAIL ") for line in tail if line.startswith("XFAIL")]
    return {"exit_code": run.returncode, "summary": summary, "xfailed": xfailed,
            "pass": run.returncode == 0 and "failed" not in summary and "xpassed" not in summary}


def main():
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gates run only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit")
    start = time.perf_counter()
    h, w = build_design()
    cases = spectrum_cases(h, w)
    g3, ref = tail_gate()
    nis_errors, first_refusal = nis_gate_rows(ref)
    g4 = guard_record()
    g1 = all(c["G1"]["pass"] for c in cases.values())
    g2 = all(c["G2"]["pass"] for c in cases.values())
    h1_cases = [c for name, c in cases.items() if name.endswith("_K_0.01")]
    hypotheses = {
        "H1": {"data_dominant_counts": [c["data_dominant_count"] for c in h1_cases],
               "K_posterior_to_prior_sd": [c["posterior_to_prior_sd"][6] for c in h1_cases],
               "supported": all(c["data_dominant_count"] == 6 and c["posterior_to_prior_sd"][6] >= 0.9
                                and c["K_mode"]["singular_value"] <= 1.0 for c in h1_cases)},
        "H2": {"first_refusal_sigma": first_refusal,
               "supported": len(first_refusal) == 4 and all(8.2 <= s <= 8.4 for s in first_refusal.values())}}
    verdict = "PASS" if g1 and g2 and g3["pass"] else "FAIL"
    scores = {"verdict": verdict, "G1_pass": g1, "G2_pass": g2, "G3": g3, "G4": g4, "hypotheses": hypotheses}
    raw = {"design_shape": list(h.shape), "sigma_range_m": float(1.0 / np.sqrt(w[0])), "cases": cases,
           "chi_square_nis_gate_rel_error": nis_errors, "ljung_box": ljung_box_rows(), "seed": SEED,
           "wall_s": time.perf_counter() - start, "source": source, "source_at_end": source_revision(),
           "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
