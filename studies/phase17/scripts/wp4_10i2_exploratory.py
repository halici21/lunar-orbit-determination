"""WP4.10-I2 exploration: repair of the two G1 failures of WP4.10-I. Spent seeds, no verdict.

Two independent choices per chain of arcs:

* first arc handed over: ``production`` (the estimator result as it is, WP4.10-I) or
  ``refit`` (the orbit-frame fit of ``lunar_od.arc_handoff`` without a prior, started at
  that result and run to convergence) or ``better`` (that fit only where it lowers the cost
  by more than the 1e-4 chi-square point, or the P point for ``betterP``; otherwise the
  estimator result) or ``enough`` (that fit only with two measurements per unknown);
* outlier mask: ``hard`` (3 sigma on the raw residual, WP4.10-I), ``snoop`` (one rejection
  at a time on the residual over its own standard deviation, Baarda 1968), ``subsetL``
  (mask and fit minimise one truncated quadratic cost with limit L sigma), ``subsetL+check``
  (the same, and the prior is dropped when the arc alone contradicts it) or ``oracle``
  (the simulated outliers are known and removed).

    python studies/phase17/scripts/wp4_10i2_exploratory.py

``enough/subset3+check`` is the proposed repair. A run takes about one hour. The record
``wp4_10i2_exploratory.json`` comes from commit 6e13f3a; the rule ``hard`` needs the
production code of that commit. Later additions: the mask search starts once more when no
mask is admissible (``reject_worst``, see the amendment log), and ``run_trial`` can return
the estimates for the parity control V2.

Units: m, m/s, rad, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from typing import Any

import numpy as np
from scipy.stats import chi2

import lunar_od as lod
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
import wp4_10i_formal_handoff as driver
from lunar_od import arc_handoff as ah
from lunar_od import arc_outliers as ao
from lunar_od import estimators as est
from lunar_od import scenarios as sc
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.orbit_frame import orbit_frame_state, orbit_frame_state_jacobian
from lunar_od.run_provenance import source_revision

SIGMA = ao.OUTLIER_SIGMA
PRIOR_REJECTION = 1e-4          # false-alarm probability of the prior check, per arc
COMPONENTS = {"position": 3, "range_rate": 4, "two_way_range": 1}     # per measurement row
OUT = driver.base.RESULTS / "wp4_10i2_exploratory.json"


def snoop(e: np.ndarray, design: np.ndarray, prior: np.ndarray, xi: np.ndarray, active: np.ndarray) -> np.ndarray:
    """Mask from the linearised problem at ``xi``: drop the worst, take back what fits, repeat."""
    active, seen = active.copy(), set()
    while active.tobytes() not in seen:
        seen.add(active.tobytes())
        rows = np.vstack([design[active], prior])
        size = np.linalg.norm(rows, axis=0)
        q, r = np.linalg.qr(rows / size)
        step = np.linalg.solve(r, q.T @ np.concatenate([e[active], -prior @ xi]))
        post = e - design / size @ step
        leverage = np.sum(np.linalg.solve(r.T, (design / size).T) ** 2, axis=0)
        t = np.abs(post) / np.sqrt(np.where(active, np.maximum(1.0 - leverage, 1e-12), 1.0 + leverage))
        worst = int(np.argmax(np.where(active, t, 0.0)))
        back = ~active & (t <= SIGMA)
        if active[worst] and t[worst] > SIGMA:
            active[worst] = False
        elif back.any():
            active |= back
        else:
            break
    return active


def subset(e: np.ndarray, design: np.ndarray, prior: np.ndarray, xi: np.ndarray, active: np.ndarray,
           limit: float, search: bool = True) -> np.ndarray:
    """Mask that minimises ``sum over kept of e^2 + limit^2 per rejection + prior cost``, linearised at ``xi``.

    The truncated quadratic loss. Alternating descent from several starts: every measurement
    kept, the given mask, and one more rejection at a time from the best mask found.
    """
    size = np.linalg.norm(np.vstack([design, prior]), axis=0)
    a, p, z = design / size, prior / size, -prior @ xi
    # keep one more row than unknowns: without that the arc cannot show an outlier
    most = min(int(ao.MAX_OUTLIER_FRACTION * e.size), max(0, e.size + len(prior) - xi.size - 1))

    def descend(keep: np.ndarray) -> tuple[float, np.ndarray]:
        value = np.inf
        while True:
            m, b = np.vstack([a[keep], p]), np.concatenate([e[keep], z])
            step = np.linalg.lstsq(m, b, rcond=None)[0]
            post = e - a @ step
            renewed = np.abs(post) <= limit
            if e.size - renewed.sum() > most:
                return np.inf, keep
            new = float(np.sum(np.minimum(post**2, limit**2)) + np.sum((z - p @ step) ** 2))
            if np.array_equal(renewed, keep) or new >= value - 1e-9:
                return new, renewed
            value, keep = new, renewed

    def reject_worst() -> tuple[float, np.ndarray]:
        keep = np.ones(e.size, bool)
        for _ in range(most):
            costs = np.full(e.size, np.inf)
            for i in np.flatnonzero(keep):
                m = keep & (np.arange(e.size) != i)
                b = np.concatenate([e[m], z])
                step = np.linalg.lstsq(np.vstack([a[m], p]), b, rcond=None)[0]
                costs[i] = np.sum((e[m] - a[m] @ step) ** 2) + np.sum((z - p @ step) ** 2)
            keep[int(np.argmin(costs))] = False
            found = descend(keep)
            if np.isfinite(found[0]):
                return found
        return np.inf, keep

    everything = np.ones(e.size, bool)
    best = min((descend(k) for k in (active, everything)), key=lambda c: c[0])
    if search and not np.isfinite(best[0]):
        best = reject_worst()
    while search and most > 0:
        trials = []
        for i in np.flatnonzero(best[1]):
            keep = best[1].copy()
            keep[i] = False
            trials.append(descend(keep))
        challenger = min(trials, key=lambda c: c[0], default=best)
        if not challenger[0] < best[0] - 1e-6:
            break
        best = challenger                 # also leaves a start that rejected too many
    return best[1] if np.isfinite(best[0]) else everything


def fit_truncated(rows: Any, solve: Any, root: np.ndarray, prior: np.ndarray, limit: float,
                  start: np.ndarray | None = None, search: bool = True):
    """Fit and mask of one objective: a new mask is taken only when the whole cost falls."""
    active = np.ones(root.size, bool)
    best = solve(active, np.zeros(prior.shape[1]) if start is None else start)
    for _ in range(ao.MAX_MASK_ROUNDS):
        e, design = rows(best.xi)
        renewed = subset(root * e, root[:, None] * design, prior, best.xi, active, limit, search)
        if np.array_equal(renewed, active):
            return best, active
        trial = solve(renewed, best.xi)
        if not trial.cost + limit**2 * (~renewed).sum() < best.cost + limit**2 * (~active).sum():
            return best, active
        best, active = trial, renewed
    return replace(best, converged=False, detail="OUTLIER_MASK_NOT_STABLE"), active


def without_bad_prior(rows: Any, solve: Any, root: np.ndarray, limit: float, kept: tuple, search: bool):
    """Drop the prior when this arc alone contradicts it: the cost it adds is chi-square(n)."""
    def total(result: ah.MapFit, active: np.ndarray) -> float:
        return result.cost + limit**2 * float((~active).sum())

    n, critical = kept[0].xi.size, float(chi2.isf(PRIOR_REJECTION, kept[0].xi.size))
    nothing = np.zeros((0, n))
    if root.size < 2 * n:
        return kept                                      # too little redundancy to judge the prior
    e, design = rows(kept[0].xi)
    mask = subset(root * e, root[:, None] * design, nothing, kept[0].xi, kept[1], limit, search)
    a = root[mask, None] * design[mask]
    size = np.linalg.norm(a, axis=0)
    b = (root * e)[mask]
    free = float(np.sum((b - a / size @ np.linalg.lstsq(a / size, b, rcond=None)[0]) ** 2))
    if total(*kept) - free - limit**2 * float((~mask).sum()) <= critical:
        return kept                                      # linear screen, no propagation
    alone = ah.map_fit(lambda z: tuple_of(rows, root, mask, z), nothing, kept[0].xi)
    if not alone.converged or total(*kept) - total(alone, mask) <= critical:
        return kept
    return fit_truncated(rows, lambda m, z: ah.map_fit(lambda y: tuple_of(rows, root, m, y), nothing, z),
                         root, nothing, limit, alone.xi, search)


def tuple_of(rows: Any, root: np.ndarray, active: np.ndarray, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    e, design = rows(z)
    return (root * active) * e, (root * active)[:, None] * design


def fit(rows: Any, weights: np.ndarray, prior: np.ndarray, rule: str, hit: np.ndarray) -> tuple[ah.MapFit, np.ndarray]:
    """One arc with the given mask rule; returns the fit and its active measurements."""
    root = np.sqrt(weights)

    def solve(active: np.ndarray, start: np.ndarray) -> ah.MapFit:
        def model(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
            e, design = rows(z)
            return (root * active) * e, (root * active)[:, None] * design
        return ah.map_fit(model, prior, start)

    xi, active = np.zeros(prior.shape[1]), np.ones(weights.size, bool)
    if rule == "none" or rule == "oracle":
        active = ~hit if rule == "oracle" else active
        return solve(active, xi), active
    if rule == "hard":
        raise ValueError("the rule 'hard' is the WP4.10-I code: run this script at commit 6e13f3a")
    if rule.startswith(("subset", "local")):
        search = rule.startswith("subset")
        limit = float(rule.removeprefix("subset").removeprefix("local").removesuffix("+check"))
        kept = fit_truncated(rows, solve, root, prior, limit, search=search)
        if not rule.endswith("+check") or not prior.size:
            return kept
        return without_bad_prior(rows, solve, root, limit, kept, search)
    for _ in range(ao.MAX_MASK_ROUNDS):
        result = solve(active, xi)
        xi = result.xi
        e, design = rows(xi)
        renewed = snoop(root * e, root[:, None] * design, prior, xi, active)
        if np.array_equal(renewed, active):
            return result, active
        active = renewed
    return replace(result, converged=False, detail="OUTLIER_MASK_NOT_STABLE"), active


def solve_arc(arc: ah.HandoffArc, dynamics: ah.HandoffDynamics, x0: np.ndarray, covariance: np.ndarray | None,
              rule: str, hit: np.ndarray):
    """Estimate, covariance, convergence and mask of one arc; ``covariance`` None means no prior."""
    arc = ah._validated(arc, x0)
    prior = np.zeros((0, x0.size)) if covariance is None else ah.prior_sqrt_information(covariance, x0)
    row_function, weight_function = ah._ROWS[arc.measurement_type]

    def rows(z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        e, design, bias = row_function(arc, dynamics, orbit_frame_state(z[:6], x0[:6]), x0[6:] + z[6:])
        return e, np.hstack([design @ orbit_frame_state_jacobian(z[:6], x0[:6]), bias])

    result, active = fit(rows, weight_function(arc.obs_data, arc.pass_geo), prior, rule, hit)
    inverse = ah._to_state(result.xi, x0) @ np.linalg.inv(ah._upper_triangular(result.rows))
    x = np.concatenate([orbit_frame_state(result.xi[:6], x0[:6]), x0[6:] + result.xi[6:]])
    return x, inverse @ inverse.T, result.converged, active


def gain(arc: ah.HandoffArc, dynamics: ah.HandoffDynamics, x: np.ndarray, new: tuple, rule: str) -> float:
    """Cost of the estimator result minus cost of the refit (truncated when outliers are rejected)."""
    arc = ah._validated(arc, x)
    row_function, weight_function = ah._ROWS[arc.measurement_type]
    root = np.sqrt(weight_function(arc.obs_data, arc.pass_geo))
    limit = np.inf if rule in ("none", "oracle") else SIGMA

    def cost(state: np.ndarray) -> float:
        e = root * row_function(arc, dynamics, state[:6], state[6:])[0]
        return float(np.sum(np.minimum(e**2, limit**2)))
    return cost(x) - cost(new[0])


def add_outliers(arcs: tuple[Any, ...], measurement_type: str, columns: slice, seed: int) -> None:
    """The outlier model of WP4.10-I for every measurement type (the same draws for range rate)."""
    rng = np.random.default_rng(np.random.SeedSequence([seed, 9]))
    for arc in arcs:
        weights = prototype.WEIGHTS[measurement_type](arc.obs_data, arc.pass_geo)
        sigma = 1.0 / np.sqrt(weights).reshape(arc.obs_data.shape[0], -1)
        hit = rng.random(sigma.shape) < prototype.OUTLIER_FRACTION
        arc.obs_data[:, columns] += (hit * sigma * rng.choice([-1.0, 1.0], sigma.shape)
                                     * rng.uniform(*prototype.OUTLIER_SIGMAS, sigma.shape))


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, tuple, int, float],
              states: bool = False) -> dict[str, np.ndarray]:
    """All variants of one seeded chain: NEES/6, position error (m), convergence, mask errors.

    With ``states`` the array of a variant holds the estimated states of its arcs instead.
    """
    name, scenario, settings, seed, variants, ah.MAX_ITERATIONS, ah.LAMBDA_FIRST = job
    settings = {k: settings[k] for k in ("rtol", "atol", "max_iter")}
    robust, bias = bool(scenario.get("robust_outlier_rejection")), "bias_mode" in scenario
    setup = driver.base._setup(name, scenario)
    arcs, eph = driver.base._arcs(setup, scenario, seed), setup["ephemeris"]
    prototype.corrupt({"bias": bias}, arcs, seed)
    clean = [a.obs_data.copy() for a in arcs]
    columns = slice(1, 1 + COMPONENTS[scenario["measurement_type"]])
    if robust:
        add_outliers(arcs, scenario["measurement_type"], columns, seed)
    hits = [(a.obs_data[:, columns] != c[:, columns]).reshape(-1) if robust else None for a, c in zip(arcs, clean)]
    options = {"bias_mode": scenario["bias_mode"], "initial_bias": np.zeros(4)} if bias else {}
    first = lod.run_batch_arc_sequence(
        arcs[:1], scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
        eph.earth_position, eph.sun_position, robust_outlier_rejection=robust,
        cold_start_bank=[driver.base._cold_start(seed)], **settings, **options).arc_results[0]
    rtol, atol = ah.handoff_tolerances(settings["rtol"], settings["atol"])
    dynamics = ah.HandoffDynamics(setup["mu"], eph.earth_position, eph.sun_position, rtol, atol)
    noise, out = ah.handoff_process_noise(None), {}
    for how, rule in variants:
        rule = rule if robust else "none"
        rows, estimates = [], []
        for i, arc in enumerate(arcs):
            problem = ah.HandoffArc(scenario["measurement_type"], arc.t_pass_s, arc.obs_data, arc.pass_geo,
                                    scenario.get("bias_mode"), robust)
            size = arc.obs_data.shape[0] * COMPONENTS[scenario["measurement_type"]]
            active = np.ones(size, bool)
            if i == 0:
                x = np.concatenate([first.estimated_state, first.estimated_bias])
                p, ok = first.posterior_covariance, first.algorithmic_success
                if how != "production" and not (how == "enough" and size < 2 * x.size):
                    new = solve_arc(problem, dynamics, x, None, rule, hits[0])
                    if not how.startswith("better") or (new[2] and gain(problem, dynamics, x, new, rule) > chi2.isf(
                            float(how.removeprefix("better") or PRIOR_REJECTION), x.size)):
                        x, p, ok, active = new
            else:
                x0, prior = sc._propagate_formal_handoff(
                    x[:6], p, float(arcs[i - 1].t_pass_s[0]), float(arc.t_pass_s[0]), *setup["mu"],
                    eph.earth_position, eph.sun_position, noise, rtol=rtol, atol=atol)
                x, p, ok, active = solve_arc(problem, dynamics, np.concatenate([x0, x[6:]]), prior, rule, hits[i])
            estimates.append(x[:6])
            truth = arc.truth_state_history_mci[0, :6]
            hit = np.zeros(size, bool) if hits[i] is None else hits[i]
            rows.append([core.orbit_frame_nees(x[:6], truth, p[:6, :6]) / 6.0, np.linalg.norm(x[:3] - truth[:3]),
                         ok, (active & hit).sum(), (~active & ~hit).sum(), hit.sum(), size])
        out[f"{how}/{rule}"] = np.array(estimates if states else rows, dtype=float)
    return out


FINAL = "enough/subset3+check"
#: scenario, seed base, outliers added, trials, smallest LM damping, variants
SUITE: tuple[tuple[str, int, bool, int, float, tuple[str, ...]], ...] = (
    ("P6_OUTLIERS", 41008, True, 200, 1e-4, ("production/hard", "refit/hard", "refit/oracle")),
    ("P6_OUTLIERS", 41008, True, 200, 1e-12, (
        "production/oracle", "refit/hard", "refit/snoop", "refit/local3+check", "refit/subset3",
        "better/subset3+check", "refit/oracle", FINAL)),
    ("P6_OUTLIERS", 41005, True, 200, 1e-12, (
        "production/hard", "refit/hard", "refit/local3+check", "better/subset3+check", FINAL)),
    ("P2_POSITION", 41008, True, 200, 1e-12, ("production/hard", "better/subset3+check", FINAL)),
    ("P3_ELLIPTIC", 41008, True, 200, 1e-12, ("production/hard", FINAL)),
    ("P4_TWO_WAY_RANGE", 41008, True, 200, 1e-12, ("production/hard", FINAL)),
    ("P5_GLOBAL_BIAS", 41008, True, 200, 1e-12, ("production/hard", FINAL)),
    ("P4_TWO_WAY_RANGE", 41008, False, 200, 1e-12, ("production/none", "refit/none", "enough/none")),
    *((name, base, False, 200, 1e-12, ("production/none", "enough/none")) for name, base in (
        ("P1_RANGE_RATE", 41008), ("P2_POSITION", 41008), ("P3_ELLIPTIC", 41008), ("P3_ELLIPTIC", 41005),
        ("P5_GLOBAL_BIAS", 41008), ("P5_GLOBAL_BIAS", 41005), ("P8_HELD_OUT", 41008))),
    ("P7_28_DAY_BLS", 41008, False, 48, 1e-12, ("production/none", "enough/none")),
)


def attempt(job: tuple) -> dict[str, np.ndarray] | str:
    """:func:`run_trial`, or the reason why the first-arc estimator refused the arc."""
    try:
        return run_trial(job)
    except est.RankDeficientCovarianceError as exc:
        return str(exc)


def summary(a: np.ndarray) -> dict[str, Any]:
    """Figures of one variant; ``a`` has the axes trials, arcs, columns of :func:`run_trial`."""
    later = a[:, 1:, 0].mean(0)
    return {"later_arc_max": round(float(later.max()), 3), "later_arc_mean": round(float(later.mean()), 3),
            "nees_over_6_per_arc": a[..., 0].mean(0).round(3).tolist(),
            "trials_above_5_arc_1_and_later": [int((a[:, 0, 0] > 5).sum()), int((a[:, 1:, 0] > 5).any(1).sum())],
            "rms_position_m_median": round(float(np.median(np.sqrt((a[:, 1:, 1] ** 2).mean(1)))), 3),
            "converged_arc_1_and_worst_later": [float(a[:, 0, 2].mean()), float(a[:, 1:, 2].mean(0).min())],
            "missed_outliers_arc_1_and_later": [int(a[:, 0, 3].sum()), int(a[:, 1:, 3].sum())],
            "good_data_rejected_arc_1_and_later": [int(a[:, 0, 4].sum()), int(a[:, 1:, 4].sum())],
            "outliers_in_total": int(a[..., 5].sum())}


def main() -> None:
    design, cases = driver.load_spec()["design"], []
    for name, base, outliers, trials, damping, variants in SUITE:
        s = {**design["scenarios"][name], **({"robust_outlier_rejection": True} if outliers else {})}
        split = tuple(tuple(v.split("/")) for v in variants)
        jobs = [(name, s, design["settings"], t.seed, split, ah.MAX_ITERATIONS, damping)
                for t in make_trial_specs(trials, base)]
        with ProcessPoolExecutor(8) as pool:
            rows = list(pool.map(attempt, jobs))
        good = [r for r in rows if not isinstance(r, str)]
        cases.append({"scenario": name, "seed_base": base, "outliers": outliers, "trials": trials,
                      "smallest_damping": damping, "refused_by_first_arc_estimator": len(rows) - len(good),
                      "variants": {v: summary(np.stack([r[v] for r in good])) for v in variants}})
        print(name, base, outliers, {v: c["later_arc_max"] for v, c in cases[-1]["variants"].items()}, flush=True)
    out = {"status": "exploratory, spent seeds, no verdict", "source": source_revision(driver.ROOT), "cases": cases}
    OUT.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
