"""Write tests/fixtures/tail_reference.json: chi-square tail reference values at 60 significant digits (EU M8).

mpmath is not a project dependency. Run this once in an ephemeral environment, from the repository root::

    uv run --no-project --with mpmath==1.3.0 python tools/make_tail_reference.py

Grid (studies/phase17/configs/eu_m8_information_spectrum_predeclaration.json, gate G3): dof 1, 2, 3, 4, 5, 6, 8, 10,
20, 50, 100; x at 41 points geometric from 1e-2 to 1e6; sigma 1 to 20 in steps of 0.5. Per (dof, x): the survival
function ``Q(dof/2, x/2)`` (regularised upper incomplete gamma) and its natural logarithm. Per (dof, sigma): the
chi-square quantile whose upper tail is ``erfc(sigma / sqrt 2)``, by bisection on ``Q`` to 1e-40 relative. Values are
stored as decimal strings with 25 significant digits; x and sigma are stored as the shortest repr of their double,
so ``float(x)`` gives back exactly the argument the reference was computed at.
"""
from __future__ import annotations

import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 60
DOFS = (1, 2, 3, 4, 5, 6, 8, 10, 20, 50, 100)
# Each x is the double nearest to the geometric point, and the reference is evaluated at that double: the log survival
# changes by about (x / 2) * 1.1e-16 under a rounding of x, 5.5e-11 at x = 1e6, which would otherwise enter the check.
XS = [mp.mpf(float(mp.mpf(10) ** (mp.mpf(-2) + mp.mpf(8) * i / 40))) for i in range(41)]
SIGMAS = [mp.mpf(2 + i) / 2 for i in range(39)]  # 1.0 ... 20.0
OUT = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "tail_reference.json"


def survival(x, dof):
    return mp.gammainc(mp.mpf(dof) / 2, x / 2, mp.inf, regularized=True)


def quantile(dof, sigma):
    """x with survival(x, dof) = erfc(sigma / sqrt 2); bisection, survival is decreasing in x."""
    tail = mp.erfc(sigma / mp.sqrt(2))
    lo, hi = mp.mpf(0), mp.mpf(1)
    while survival(hi, dof) > tail:
        hi *= 2
    while hi - lo > hi * mp.mpf(10) ** -40:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if survival(mid, dof) > tail else (lo, mid)
    return (lo + hi) / 2


def main() -> None:
    text = lambda v: mp.nstr(v, 25, min_fixed=-3, max_fixed=3)  # noqa: E731
    sf_rows = [{"dof": k, "x": repr(float(x)), "sf": text(s), "log_sf": text(mp.log(s))}
               for k in DOFS for x in XS for s in [survival(x, k)]]
    quantile_rows = [{"dof": k, "sigma": repr(float(s)), "quantile": text(quantile(k, s))}
                     for k in DOFS for s in SIGMAS]
    OUT.write_text(json.dumps({"generator": "tools/make_tail_reference.py", "mpmath": mp.__version__, "dps": mp.mp.dps,
                               "survival": sf_rows, "quantile_from_sigma": quantile_rows}, indent=1) + "\n",
                   encoding="utf-8", newline="\n")
    print(f"wrote {OUT} ({len(sf_rows)} survival rows, {len(quantile_rows)} quantile rows)")


if __name__ == "__main__":
    main()
