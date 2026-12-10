"""F5 WP5.2: record the computed values of the external-oracle L2 gates.

Runs the same functions the tests use (tests/test_wp5_2_time_chain_vs_erfa.py and
tests/test_wp5_2_gravity_vs_pyshtools.py) and writes every gate's maximum, the reported-only
diagnostics (total-field relative error, near-pole points, ERFA dubious-year warnings) and the
oracle environment to studies/phase17/results/wp5_2_external_l2_values.json.
Predeclaration: studies/phase17/configs/wp5_2_external_l2_predeclaration.json.

    python studies/phase17/scripts/wp5_2_external_l2_values.py

Needs the SPICE kernels and LUNAR_OD_GRAVITY_ROOT (tools/fetch_gravity.py).
"""
from __future__ import annotations

import json
import platform
import subprocess
import sys
from importlib import metadata
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
OUT = ROOT / "studies" / "phase17" / "results" / "wp5_2_external_l2_values.json"

from tests import test_wp5_2_gravity_vs_pyshtools as G  # noqa: E402
from tests import test_wp5_2_time_chain_vs_erfa as T  # noqa: E402


def _worst(diff, tags):
    i = int(np.argmax(np.abs(diff)))
    return {"max_abs_s": float(abs(diff[i])), "at": T._iso(tags[i]), "n": int(diff.size)}


def time_values() -> dict:
    import erfa
    from lunar_od.spice_loader import load_spice_kernels
    load_spice_kernels(None, clear=False)
    tags = T.time_grid()
    leap, n_warn = T.leap_differences(tags)
    chain = {}
    for site in (None, *T.SITES):
        d = T.chain_differences(tags, site)
        leap_idx = [i for i, t in enumerate(tags) if t[3] == 23 and t[4] == 59 and t[5] >= 59.0]
        chain[site or "geocentric"] = {**_worst(d, tags), "limit_s": T.CHAIN_LIMIT_S,
                                       "pass": bool(np.max(np.abs(d)) <= T.CHAIN_LIMIT_S),
                                       "max_abs_leap_tags_s": float(np.max(np.abs(d[leap_idx])))}
    spice_tt = T.spice_tt_differences(tags)
    table = erfa.leap_seconds.get()
    return {
        "grid": {"n_tags": len(tags), "n_leap_second_days": len(T.leap_second_days()),
                 "first": T._iso(tags[0]), "regular_last": T._iso(max(tags))},
        "T_LEAP": {"n_nonzero": int(np.count_nonzero(leap)), "max_abs_s": float(np.max(np.abs(leap))),
                   "erfa_dubious_year_warnings": n_warn, "pass": bool(np.all(leap == 0.0)),
                   "erfa_table_last_step": [int(table[-1]["year"]), int(table[-1]["month"]),
                                            float(table[-1]["tai_utc"])],
                   "erfa_table_expires": str(erfa.leap_seconds.expires)},
        "T_CHAIN": chain,
        "T_SPICE_TT": {**_worst(spice_tt, tags), "limit_s": T.SPICE_TT_LIMIT_S,
                       "pass": bool(np.max(np.abs(spice_tt)) <= T.SPICE_TT_LIMIT_S),
                       "signed_mean_s": float(np.mean(spice_tt))},
    }


def gravity_values() -> dict:
    import pyshtools
    out = {"n_gated_points": len(G.gated_points()), "n_directions": len(G.gated_directions())}
    for field in G.FIELDS:
        model = G.load_field(field)
        ref = pyshtools.SHGravCoeffs.from_file(str(G.gravity_field_path(field)), lmax=G.LMAX, format="shtools",
                                               header=True, header_units="km", r0_index=0, gm_index=1,
                                               errors=True)
        n = np.arange(G.LMAX + 1)
        lower = n[:, None] >= n[None, :]
        c_ours, s_ours = model.cbar[: G.LMAX + 1, : G.LMAX + 1], model.sbar[: G.LMAX + 1, : G.LMAX + 1]
        out[field] = {
            "gm_m3_s2": model.mu_m3_s2, "r_ref_m": model.r_ref_m,
            "G_COEF": {"c_mismatch": int(np.count_nonzero((c_ours != ref.coeffs[0]) & lower)),
                       "s_mismatch": int(np.count_nonzero((s_ours != ref.coeffs[1]) & lower)),
                       "max_abs_c_diff": float(np.max(np.abs((c_ours - ref.coeffs[0]) * lower))),
                       "max_abs_s_diff": float(np.max(np.abs((s_ours - ref.coeffs[1]) * lower))),
                       "exploratory_mismatch_excluding_degree_0": int(
                           np.count_nonzero(((c_ours != ref.coeffs[0]) | (s_ours != ref.coeffs[1])) & lower
                                            & (n[:, None] >= 1))),
                       "c00_lunar_od": float(c_ours[0, 0]), "c00_pyshtools": float(ref.coeffs[0][0, 0]),
                       "pass": bool(not np.any(((c_ours != ref.coeffs[0]) | (s_ours != ref.coeffs[1])) & lower)),
                       "gm_rel_diff": float(abs(model.mu_m3_s2 - ref.gm) / ref.gm),
                       "r0_rel_diff": float(abs(model.r_ref_m - ref.r0) / ref.r0)},
        }
        for engine in ("python", "numba"):
            rel, rel_total = G.relative_errors(engine, model, G.gated_points())
            prel, prel_total = G.relative_errors(engine, model, G.polar_points())
            worst = int(np.argmax(rel))
            by_alt = {f"{h:g}km": float(np.max(rel[[i for i, p in enumerate(G.gated_points()) if p[0] == h]]))
                      for h in G.ALTITUDES_KM}
            out[field][f"G_ACC_{engine}"] = {
                "max_rel": float(rel[worst]), "at_h_lat_lon": list(G.gated_points()[worst]),
                "median_rel": float(np.median(rel)), "max_rel_by_altitude": by_alt,
                "limit": G.ACC_REL_LIMIT, "pass": bool(rel[worst] < G.ACC_REL_LIMIT),
                "reported_total_field_max_rel": float(np.max(rel_total)),
                "reported_polar": [{"h_lat_lon": list(p), "rel": float(r), "rel_total": float(rt)}
                                   for p, r, rt in zip(G.polar_points(), prel, prel_total)],
            }
    return out


def main() -> None:
    commit = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain"], cwd=ROOT, capture_output=True,
                                text=True).stdout.strip())
    env = {p: metadata.version(p) for p in ("pyerfa", "pyshtools", "numpy", "scipy", "numba", "spiceypy",
                                             "astropy", "xarray", "boule")}
    record = {"study": "F5 WP5.2 external-oracle L2 gate values",
              "predeclaration": "studies/phase17/configs/wp5_2_external_l2_predeclaration.json",
              "git_commit": commit, "git_dirty": dirty, "python": platform.python_version(),
              "platform": platform.platform(), "packages": env,
              "time": time_values(), "gravity": gravity_values()}
    OUT.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
