"""F5 WP5.5 reader gates R1 and R2 on the downloaded GRAIL files (predeclaration
studies/phase17/configs/wp5_5_second_dataset_predeclaration.json, gates R1_TNF_FRAMING and R2_TNF_VS_ODF).

Run with the data folder as an argument and an isolated interpreter (the files are untrusted input):

    python -I studies/phase17/scripts/wp5_5_reader_gates.py <workspace>/grail_data/wp5_5

R1 frames every SFDU of the three TNF files. R2 compares, inside the A1 and A2 windows, each ODF two-way
Doppler record with the TNF value of the same station, receive time tag and count time, and every ODF ramp
record with the TNF ramp of the same station and start time. R2-X (exploratory, not a gate) compares the ODF
1 s Doppler with TNF phase interpolated to the ODF count endpoints, which TNF does not sample.
"""
from __future__ import annotations

import json
import statistics
import subprocess
import sys
from collections import Counter
from datetime import date
from fractions import Fraction
from pathlib import Path

from lunar_od.constants import SPEED_OF_LIGHT_M_S
from lunar_od.odf import read_odf_file
from lunar_od.tnf_doppler import S_BAND, TWO_WAY_PREDICTS_MODE
from lunar_od.trk234 import read_tnf_file

REPO = Path(__file__).resolve().parents[3]
OUT = REPO / "studies" / "phase17" / "results" / "wp5_5_reader_gates.json"
R3_TESTS = ("tests/test_trk234.py", "tests/test_tnf_doppler.py", "tests/test_odf.py", "tests/test_doppler_screening.py",
            "tests/test_utdf.py")
FILES = {
    "A1": ("tnf/gralugf2012_062_0025smmmv1.tnf", "odf/gralugf2012_062_0141smmmv1.odf", 177, (2012, 62)),
    "A2": ("tnf/grblugf2012_100_0325smmmv1.tnf", "odf/grblugf2012_100_0434smmmv1.odf", 181, (2012, 100)),
    "R1": ("tnf/gralugf2012_122_1015smmmv1.tnf", "odf/gralugf2012_122_1113smmmv1.odf", 177, (2012, 122)),
}
GATED_ARCS = ("A1", "A2")          # R1 is the reserve: framed (R1 gate), not compared unless it replaces an arc
DOPPLER_TOL_HZ = 1e-6
FREQ_TOL_HZ = 1e-6
RATE_TOL_HZ_S = 1e-9
MATCH_FRACTION = 0.99
TWO_WAY_ODF_TYPE = 12
#: seconds from 1950-01-01 to 2000-01-01 UTC, no leap seconds counted (ODF time tags, TRK-2-18 note 5)
EPOCH_1950_TO_2000_S = (date(2000, 1, 1) - date(1950, 1, 1)).days * 86400


def _r1(tnf, spacecraft: int) -> dict:
    two_way = [p for p in tnf.phases if p.predicts_mode == TWO_WAY_PREDICTS_MODE and p.uplink_band == S_BAND
               and p.downlink_band == S_BAND]
    kinds = Counter(f"dss{p.downlink_station}/mode{p.predicts_mode}/ul{p.uplink_band}/dl{p.downlink_band}"
                    for p in tnf.phases)
    wrong = sum(p.spacecraft_id != spacecraft for p in two_way)
    return dict(bytes=tnf.n_bytes, sfdus=tnf.n_sfdus, consumed_exactly=True, file_header=tnf.catalog is not None,
                counts_by_type={str(k): v for k, v in tnf.counts_by_type.items()},
                dt17_by_station_mode_band=dict(sorted(kinds.items())),
                spacecraft_ids=sorted({p.spacecraft_id for p in tnf.phases}),
                two_way_s_band_samples=len(two_way), two_way_wrong_spacecraft=wrong,
                receive_delay_s_by_station={str(s): sorted({p.receive_delay_s for p in tnf.phases
                                                            if p.downlink_station == s})
                                            for s in sorted({p.downlink_station for p in tnf.phases})},
                passed=wrong == 0 and len(two_way) > 0)


def _phase_table(tnf) -> dict:
    """(station, seconds past 2000 UTC) -> (phase in cycles, lock start) of the two-way S-band samples."""
    return {(p.downlink_station, p.tag.day_seconds()): (p.phase_cycles, p.phase_start) for p in tnf.phases
            if p.predicts_mode == TWO_WAY_PREDICTS_MODE and p.uplink_band == S_BAND and p.downlink_band == S_BAND
            and p.uplink_predicts_station == p.downlink_station}


def _phase_at_half(table, station, t, start):
    """Cubic Lagrange value of the phase at t + 0.5 s from samples t-1..t+2 (R2-X only), or None."""
    keys = [(station, t + k) for k in (-1, 0, 1, 2)]
    if not all(k in table and table[k][1] == start for k in keys):
        return None
    f = [table[k][0] for k in keys]
    return (-f[0] + 9 * f[1] + 9 * f[2] - f[3]) / 16


def _odf_two_way(odf, day0_s: float) -> list:
    return [o for o in odf.observations if o.data_type == TWO_WAY_ODF_TYPE and o.valid
            and o.receiving_station == o.transmitting_station
            and day0_s <= o.time_s - EPOCH_1950_TO_2000_S + o.time_ms / 1000.0 < day0_s + 86400.0]


def _compare_doppler(odf_records, table) -> dict:
    exact, diffs_x, per_station = 0, [], Counter()
    within = 0
    for o in odf_records:
        t = o.time_s - EPOCH_1950_TO_2000_S + Fraction(o.time_ms, 1000)
        half = Fraction(o.count_time_cs, 200)
        a, b = table.get((o.receiving_station, float(t - half))), table.get((o.receiving_station, float(t + half)))
        f2_scale = Fraction(240, 221) * o.reference_frequency_hz
        if a is not None and b is not None and a[1] == b[1]:
            exact += 1
            within += abs(float(f2_scale - (b[0] - a[0]) / (2 * half) - o.observable)) <= DOPPLER_TOL_HZ
            continue
        per_station[o.receiving_station] += 1
        if o.count_time_cs != 100 or float(t) % 1.0 != 0.0:
            continue
        start = table.get((o.receiving_station, float(t)), (None, None))[1]
        lo = _phase_at_half(table, o.receiving_station, float(t) - 1.0, start)
        hi = _phase_at_half(table, o.receiving_station, float(t), start)
        if lo is not None and hi is not None:
            d_hz = float(o.observable - (f2_scale - (hi - lo)))
            diffs_x.append((o.receiving_station, d_hz, d_hz * SPEED_OF_LIGHT_M_S / (2.0 * float(f2_scale))))
    return dict(odf_two_way_records=len(odf_records), same_tag_tnf_intervals=exact, agree_within_tol=within,
                fraction_agreeing=within / len(odf_records) if odf_records else 0.0,
                unmatched_by_station={str(k): v for k, v in sorted(per_station.items())}, r2x=_r2x(diffs_x))


def _stats(values) -> dict:
    a = sorted(abs(v) for v in values)
    return dict(n=len(a), mean=statistics.fmean(values), median_abs=a[len(a) // 2], p99_abs=a[int(0.99 * len(a))],
                max_abs=a[-1]) if a else dict(n=0)


def _r2x(diffs) -> dict:
    out = {"all_hz": _stats([d for _, d, _ in diffs]), "all_mps": _stats([v for _, _, v in diffs])}
    for s in sorted({s for s, _, _ in diffs}):
        out[f"dss{s}_hz"] = _stats([d for t, d, _ in diffs if t == s])
    return out


def _compare_ramps(odf, tnf) -> dict:
    tnf_ramps = {(r.station, round((r.tag.day_seconds() + EPOCH_1950_TO_2000_S) * 1e9)): r for r in tnf.ramps}
    matched, bad, missing = 0, [], 0
    for r in odf.ramps:
        t = tnf_ramps.get((r.station, r.start_ns))
        if t is None:
            missing += 1
            continue
        df = abs(float(r.frequency_hz) - t.frequency_hz)
        dr = abs(float(r.rate_hz_per_s) - t.rate_hz_per_s)
        matched += 1
        if df > FREQ_TOL_HZ or dr > RATE_TOL_HZ_S:
            bad.append(dict(station=r.station, start_ns=r.start_ns, d_freq_hz=df, d_rate_hz_s=dr))
    return dict(odf_ramps=len(odf.ramps), tnf_ramps=len(tnf.ramps), matched=matched, missing_in_tnf=missing,
                out_of_tolerance=bad[:20], n_out_of_tolerance=len(bad),
                passed=missing == 0 and not bad and len(odf.ramps) == len(tnf.ramps))


def _r3() -> dict:
    """R3: the reader's unit tests and the unchanged UTDF tests, run in a subprocess from the repository."""
    cmd = [sys.executable, "-m", "pytest", "-q", "-p", "no:randomly", *R3_TESTS]
    run = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True, check=False)
    tail = [line for line in run.stdout.splitlines() if line.strip()][-2:]
    return dict(command=" ".join(["python", *cmd[1:]]), returncode=run.returncode, summary=tail,
                passed=run.returncode == 0)


def main(root: Path) -> dict:
    result = {"predeclaration": "studies/phase17/configs/wp5_5_second_dataset_predeclaration.json",
              "tolerances": dict(doppler_hz=DOPPLER_TOL_HZ, ramp_freq_hz=FREQ_TOL_HZ, ramp_rate_hz_s=RATE_TOL_HZ_S,
                                 fraction=MATCH_FRACTION), "R1": {}, "R2": {}}
    for arc, (tnf_name, odf_name, scid, (year, doy)) in FILES.items():
        tnf = read_tnf_file(root / tnf_name)
        result["R1"][arc] = _r1(tnf, scid)
        if arc not in GATED_ARCS:
            continue
        odf = read_odf_file(root / odf_name)
        day0 = (date(year, 1, 1) - date(2000, 1, 1)).days * 86400.0 + (doy - 1) * 86400.0
        dop = _compare_doppler(_odf_two_way(odf, day0), _phase_table(tnf))
        ramps = _compare_ramps(odf, tnf)
        result["R2"][arc] = dict(doppler=dop, ramps=ramps, odf_spacecraft=odf.spacecraft_id,
                                 passed=dop["fraction_agreeing"] >= MATCH_FRACTION and ramps["passed"])
    result["R1_passed"] = all(v["passed"] for v in result["R1"].values())
    result["R2_passed"] = all(v["passed"] for v in result["R2"].values())
    result["R3"] = _r3()
    result["R3_passed"] = result["R3"]["passed"]
    return result


if __name__ == "__main__":
    res = main(Path(sys.argv[1]))
    OUT.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({k: res[k] for k in ("R1_passed", "R2_passed", "R3_passed")}), OUT)
