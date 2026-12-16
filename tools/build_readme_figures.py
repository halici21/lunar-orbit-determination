"""Draw the four result figures of the README from committed study records.

    python tools/build_readme_figures.py            # draw docs/figures/readme/*.png and sources.json
    python tools/build_readme_figures.py --check    # exit 1 if a source record changed since the drawing

No number is typed here: every plotted value is read from a record under ``studies/phase17/results``.
``sources.json`` keeps the SHA-256 of each record with LF line endings, so the check gives the same
answer on every checkout. Requires matplotlib; ``--check`` needs the standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "docs/figures/readme"
RESULTS = "studies/phase17/results/"
FIGURES = {
    "orekit-agreement.png": ["wp5_1_orekit_oracle.json"],
    "lro-three-day-arc.png": ["phase_f2p_lro_three_day_arc_edited.json", "phase_f2l_lola_scoring.json"],
    "covariance-handoff.png": ["wp4_10i3_formal_handoff_confirmation.json"],
    "filter-stress-matrix.png": ["wp4_11_filter_stress_matrix_confirmation.json"],
}
INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"
BLUE, ORANGE = "#257de0", "#f47230"


def digest(path: Path) -> str:
    """SHA-256 of a text record with LF line endings."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def stale_sources() -> list[str]:
    """Return one message for each figure whose record or image is missing or changed."""
    record = json.loads((OUTPUT / "sources.json").read_text(encoding="utf-8"))["figures"]
    problems = [f"Figure list differs from sources.json: {name}" for name in set(record) ^ set(FIGURES)]
    for name, sources in record.items():
        if not (OUTPUT / name).is_file():
            problems.append(f"Missing README figure: {name}")
        for source, expected in sources.items():
            path = ROOT / source
            if not path.is_file() or digest(path) != expected:
                problems.append(f"{name}: the record changed, draw it again: {source}")
    return problems


def load(name: str) -> dict:
    """Read one result record."""
    return json.loads((ROOT / RESULTS / name).read_text(encoding="utf-8"))


def clean(ax, grid: str | None = None) -> None:
    """Apply the shared axis style."""
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#bbbbbb")
    ax.tick_params(colors=MUTED, labelcolor=INK, length=3)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.8)


def orekit(plt):
    """Largest Orekit difference of each comparison as a fraction of its predeclared limit."""
    data = load("wp5_1_orekit_oracle.json")
    limits, dynamics, observed = data["thresholds"], data["dynamics"], data["measurements"]
    rows = [(f"Orbit, {label}", dynamics[key]["O_D_max_dr_m"], limits["O_D_m"], "m") for key, label in (
        ("D1a", "point masses, DE440"), ("D1b", "point masses, DE421"), ("D2-50", "gravity 50×50"),
        ("D2-100", "gravity 100×100"), ("D3", "solar pressure and shadow"))]
    rows += [("Two-way range, Moon-centred", observed["two_way_moon"]["max_abs"], limits["O_M2_m"], "m"),
             ("Two-way range, barycentric", observed["two_way_ssb"]["max_abs"], limits["O_M2_m"], "m"),
             ("Counted Doppler, Moon-centred", observed["cd_moon"]["max_abs"], limits["O_M3_mps"], "m/s"),
             ("Counted Doppler, barycentric", observed["cd_ssb"]["max_abs"], limits["O_M3_mps"], "m/s")]
    fig, ax = plt.subplots(figsize=(10, 4.6), constrained_layout=True)
    for y, (_, value, limit, unit) in enumerate(rows):
        inside = value <= limit
        color = BLUE if inside else ORANGE
        ax.plot([1e-3, value / limit], [y, y], color=color, linewidth=2, solid_capstyle="butt")
        ax.plot(value / limit, y, "o" if inside else "X", color=color, markersize=9 if inside else 11)
        text = f"{value * 1e6:.3g} µ{unit}"
        ax.annotate(text if inside else f"{text}  above the limit", (value / limit, y), xytext=(10, 0),
                    textcoords="offset points", va="center", color=INK)
    ax.axvline(1, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))
    ax.annotate("limit: 1 mm or 1 µm/s", (1, -0.75), xytext=(-6, 0), textcoords="offset points",
                ha="right", va="center", color=MUTED)
    ax.set(xscale="log", xlim=(1e-3, 200), ylim=(len(rows) - 0.4, -1.2), yticks=range(len(rows)),
           yticklabels=[row[0] for row in rows], xlabel="Largest difference over one day / predeclared limit")
    ax.set_title("Agreement with Orekit 13.1.9", loc="left")
    clean(ax, "x")
    return fig


def lro(plt):
    """Range residuals of every tracking pass, and the distance to the LOLA orbit."""
    run = load("phase_f2p_lro_three_day_arc_edited.json")["runs"]["S1"]
    starts: dict[tuple[int, int], list[float]] = {}
    for day in ("2009260", "2009261", "2009262"):
        for item in load("phase_f2l_lola_scoring.json")["lola"][day]["range_passes"]:
            starts.setdefault((item["pad"], item["n"]), []).append(item["t_start_h"])
    origin = min(min(hours) for hours in starts.values())
    fitted = [(starts[item["pad"], item["n"]].pop(0) - origin, item["rms_m"]) for item in run["per_pass"]]
    assert not any(starts.values()), "pass lists of F2p and F2l differ"
    # F2l and F2p time the predicted passes from different origins: use the first common pass.
    ahead = [item for item in run["prediction"]["passes"] if item["n"] > 1]
    first = load("phase_f2l_lola_scoring.json")["lola"]["2009263"]["range_passes"][0]
    shift = first["t_start_h"] - origin - ahead[0]["hours_after_fit_end"]
    predicted = [(item["hours_after_fit_end"] + shift, item["range_rms_m"]) for item in ahead]

    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True,
                                      gridspec_kw={"width_ratios": [1.25, 1]})
    left.plot(*zip(*fitted), "o", color=BLUE, markersize=8, label="fitted days")
    left.plot(*zip(*predicted), "D", color=ORANGE, markersize=7, label="predicted day")
    left.axhline(2, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))
    left.annotate("limit for the whole fit: 2 m", (0, 2), xytext=(0, 5), textcoords="offset points", color=MUTED)
    left.set(xlabel="Time since the first observation (h)", ylabel="Residual RMS of one pass (m)",
             ylim=(0, 8.2), xlim=(-3, 91))
    left.set_title(f"A  Range fit: {run['postfit_rms_m']:.2f} m RMS over {len(fitted)} passes", loc="left")
    left.legend(frameon=False, loc="upper left")
    clean(left, "y")

    height = 0.34
    for offset, color, values in ((-height / 2 - 0.02, BLUE, run["ric_rms_m"]),
                                  (height / 2 + 0.02, ORANGE, run["prediction"]["ric_rms_m"])):
        right.barh([axis + offset for axis in range(3)], values, height=height, color=color)
        for axis, value in enumerate(values):
            right.annotate(f"{value:.1f} m", (value, axis + offset), xytext=(5, 0),
                           textcoords="offset points", va="center", color=INK)
    right.set(yticks=range(3), yticklabels=["radial", "along-track", "cross-track"], xlim=(0, 15),
              ylim=(2.6, -0.6), xlabel="RMS difference from the LOLA orbit (m)")
    right.set_title("B  Orbit against the LOLA reference", loc="left")
    clean(right, "x")
    return fig


def handoff(plt):
    """Largest mean NEES/6 of any arc, former against current covariance handoff."""
    names = ("Range and range-rate", "Position", "Elliptic orbit", "Two-way range", "Measurement bias",
             "Outliers", "28 days, BLS-LM", "200 km orbit", "150 km orbit", "150 km orbit, outliers",
             "Position, outliers", "Elliptic orbit, outliers", "Held-out 120 km orbit", "Held-out orbit, outliers")
    data = load("wp4_10i3_formal_handoff_confirmation.json")["scenarios"]
    assert len(data) == len(names)
    rows = [(name, item["variants"]["BASE"]["anees_over_6_max"], item["variants"]["NEW"]["anees_over_6_max"])
            for name, item in zip(names, data.values())]
    rows.sort(key=lambda row: -row[1])
    fig, ax = plt.subplots(figsize=(10, 5.4), constrained_layout=True)
    for y, (_, before, after) in enumerate(rows):
        ax.plot([after, before], [y, y], color="#cfcfcf", linewidth=2, zorder=1)
    ax.plot([row[1] for row in rows], range(len(rows)), "D", color=ORANGE, markersize=8, label="former handoff")
    ax.plot([row[2] for row in rows], range(len(rows)), "o", color=BLUE, markersize=9, label="current handoff")
    ax.axvline(1.5, color=MUTED, linewidth=1.5, linestyle=(0, (4, 3)))
    ax.annotate("limit 1.5", (1.5, -0.85), xytext=(6, 0), textcoords="offset points", va="center", color=MUTED)
    ax.set(xscale="log", xlim=(0.5, 2e6), ylim=(len(rows) - 0.4, -1.4), yticks=range(len(rows)),
           yticklabels=[row[0] for row in rows],
           xlabel="Largest mean NEES/6 of any arc (1 = the stated covariance is correct)")
    ax.set_title("Covariance handed from arc to arc: 14 synthetic scenarios", loc="left")
    ax.legend(frameon=False, loc="lower right")
    clean(ax, "x")
    return fig


def stress(plt):
    """Label and mean NEES/6 of the four main estimators in each stress cell."""
    rows = {"C0": "20 m prior, 4 h arc", "C13": "20 m prior, held-out orbit", "C4": "Position measurements",
            "C7": "Tracking gap", "C6": "24 h arc", "C1": "200 m prior", "C5": "2 km prior, position",
            "C8": "2 km prior, tracking gap", "C2": "2 km prior", "C14": "2 km prior, held-out orbit",
            "C3": "20 km prior", "C10": "Measurement outliers", "C9": "Coloured noise",
            "C12": "Solar pressure missing", "C11": "1 % of lunar J2 missing"}
    columns = {"IEKS": "Iterated smoother", "BLS_LM": "BLS-LM", "SRUKF": "SR-UKF", "EKF": "EKF"}
    styles = {"CONSISTENT": ("#cce3fd", "✓"), "OPTIMISTIC": ("#fbc9ae", "▲"), "NOT_ROBUST": ("#e6e6e6", "–")}
    cells = load("wp4_11_filter_stress_matrix_confirmation.json")["cells"]
    assert set(rows) == set(cells)
    fig, ax = plt.subplots(figsize=(10, 6.2), constrained_layout=True)
    for y, cell in enumerate(rows):
        for x, name in enumerate(columns):
            item = cells[cell]["estimators"][name]
            color, sign = styles[item["label"]]
            ax.add_patch(plt.Rectangle((x - 0.48, y - 0.44), 0.96, 0.88, color=color, linewidth=0))
            mean = item["r_mean"]
            number = (f"{mean:.2f}" if mean < 10 else f"{mean:.1f}" if mean < 100 else f"{mean:,.0f}" if mean < 1e5
                      else f"{mean:.1e}".replace("e+0", "e"))
            if item["label"] == "NOT_ROBUST":
                number = f"{item['failed']} failed"
            ax.text(x, y, f"{sign}  {number}", ha="center", va="center", color=INK)
    ax.set(xlim=(-0.5, len(columns) - 0.5), ylim=(len(rows) - 0.5, -0.5), xticks=range(len(columns)),
           xticklabels=list(columns.values()), yticks=range(len(rows)), yticklabels=list(rows.values()))
    ax.xaxis.tick_top()
    ax.tick_params(length=0, labelcolor=INK)
    ax.spines[:].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=styles[key][0]) for key in styles]
    fig.legend(handles, ["✓  covariance correct", "▲  too confident", "–  not robust: failed trials of 300"],
               loc="outside lower center", ncols=3, frameon=False)
    ax.set_title("Mean NEES/6 in 15 conditions, 300 trials each (1 = correct)", loc="left", pad=14)
    return fig


def build() -> None:
    """Draw every figure and write the source record."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 13, "axes.titleweight": "bold",
                         "axes.labelcolor": INK, "text.color": INK, "font.family": "DejaVu Sans",
                         "figure.constrained_layout.w_pad": 0.14, "figure.constrained_layout.h_pad": 0.14})
    OUTPUT.mkdir(parents=True, exist_ok=True)
    drawings = dict(zip(FIGURES, (orekit, lro, handoff, stress)))
    for name, draw in drawings.items():
        figure = draw(plt)
        figure.savefig(OUTPUT / name, dpi=200, facecolor="white", metadata={"Software": None})
        plt.close(figure)
    record = {"producing_script": "tools/build_readme_figures.py", "matplotlib": matplotlib.__version__,
              "hash": "SHA-256 of the record with LF line endings",
              "figures": {name: {RESULTS + source: digest(ROOT / RESULTS / source) for source in sources}
                          for name, sources in FIGURES.items()}}
    (OUTPUT / "sources.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true", help="compare the records with sources.json; draw nothing")
    if not parser.parse_args().check:
        build()
    problems = stale_sources()
    for problem in problems:
        print(problem)
    return bool(problems)


if __name__ == "__main__":
    sys.exit(main())
