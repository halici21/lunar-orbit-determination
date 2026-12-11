"""F5 WP5.5: one GRAIL arc -- data preparation, screening and the OD problem (study code).

Predeclaration: studies/phase17/configs/wp5_5_second_dataset_predeclaration.json. The dynamics and numerics are
phase_f2_lro_od.py's (imported, unchanged): GL1800F to degree 300 in MOON_PA_DE440, DE440 Earth and Sun, cannonball
SRP with K estimated, along-track once-per-revolution empirical accelerations C_T and S_T, central-difference
sensitivities, 10 s grid, rtol/atol 1e-12/1e-13. The observable is the production counted Doppler of the
'barycentric_dsn_media' route (DSN_LIGHT_TIME_MODEL, climatology media for the link frequencies, exact
event-epoch sxform station states) with the station's TRK-2-34 uplink ramp. Observed values come from
lunar_od.tnf_doppler (see its docstring for the observable definition).
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from dataclasses import dataclass
from datetime import date, datetime, timedelta
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase_f2_lro_od as F2  # noqa: E402

REPO = HERE.parents[2]
MANIFEST = REPO / "studies" / "phase17" / "configs" / "wp5_5_grail_data_manifest.json"
SPK_NAME = "spk/grail_120301_120529_sci_v02.bsp"
ARCS = {
    "A1": dict(tnf="tnf/gralugf2012_062_0025smmmv1.tnf", thr="thr/thr1b_2012_03_02_a_04.asc", scid=177,
               naif="-177", day=(2012, 62)),
    "A2": dict(tnf="tnf/grblugf2012_100_0325smmmv1.tnf", thr="thr/thr1b_2012_04_09_b_04.asc", scid=181,
               naif="-181", day=(2012, 100)),
    "R1": dict(tnf="tnf/gralugf2012_122_1015smmmv1.tnf", thr="thr/thr1b_2012_05_01_a_04.asc", scid=177,
               naif="-177", day=(2012, 122)),
}
COUNT_TIME_S = 10.0
SIGMA_DOP_MPS = 1e-4
ELEVATION_MASK_DEG = 10.0
RUN_GAP_S = 60.0
THRUSTER_MARGIN_S = 60.0
MAX_RATE_MPS = 3000.0
RAMP_LEAD_S = 10.0
A1_THRESHOLD_MPS, A1_WINDOW, A1_MIN_NEIGHBOURS = 0.020, 4, 6
EMP_PRIOR = {7: (0.0, F2.EMP_PRIOR_SIGMA), 8: (0.0, F2.EMP_PRIOR_SIGMA)}
N_PAR = 9
C_LIGHT_MPS = 299792458.0


def load_kernels(root: Path) -> None:
    """Project kernels (DE440, MEASURED Earth orientation) plus the GRAIL SPK, checked against the manifest."""
    import spiceypy as spice
    from lunar_od.spice_loader import load_spice_kernels
    load_spice_kernels(ephemeris="DE440", earth_orientation="MEASURED")
    rows = {r["file"]: r for r in json.loads(MANIFEST.read_text(encoding="utf-8"))["rows"]}
    spk = root / SPK_NAME
    if hashlib.sha256(spk.read_bytes()).hexdigest() != rows[SPK_NAME]["sha256"]:
        raise RuntimeError(f"{spk} does not match its SHA-256 in {MANIFEST}")
    spice.furnsh(str(spk))


def _thruster_events(path: Path, et0: float) -> list[float]:
    """THR1B event epochs as pass seconds, each read both as UTC and as TDB seconds past 2000-01-01 12:00
    (the file does not name its time scale; UNVERIFIED), so the 60 s screen covers either reading."""
    from lunar_od import station_time as ST
    lines = path.read_text(encoding="ascii").splitlines()
    body = lines[[i for i, line in enumerate(lines) if line.startswith("END OF HEADER")][0] + 1:]
    out = []
    for line in body:
        if not line.strip():
            continue
        sec, usec = (int(v) for v in line.split()[:2])
        value = sec + usec * 1e-6
        utc = datetime(2000, 1, 1, 12) + timedelta(seconds=value)
        sod = utc.hour * 3600 + utc.minute * 60 + utc.second + utc.microsecond * 1e-6
        out.append(float(ST.utc_to_tdb_seconds([(utc.year, utc.month, utc.day, sod)], et0)[0]))
        out.append(value - et0)
    return out


@dataclass
class Interval:
    station: str
    utc_start: str
    t_a: float
    t_b: float
    obs: float
    codes: list


def _station_name(dss: int) -> str | None:
    from lunar_od.dsn_stations import DSN_STATION_NAMES, ESTIMATED_LOCATIONS
    name = f"DSS-{dss}"
    return name if name in DSN_STATION_NAMES and name not in ESTIMATED_LOCATIONS else None


def _ramp_tables(tnf, scid, stations, et0, sites) -> dict:
    from lunar_od import station_time as ST
    from lunar_od.tnf_doppler import station_ramps
    out = {}
    for dss, name in stations.items():
        recs = station_ramps(tnf.ramps, dss, scid)
        if not recs:
            continue
        epochs = ST.utc_to_tdb_seconds([r.tag.calendar() for r in recs], et0, sites[name])
        out[name] = dict(epochs=[float(e) for e in epochs], freqs=[r.frequency_hz for r in recs],
                         rates=[r.rate_hz_per_s for r in recs], reference_hz=recs[0].frequency_hz,
                         types=[r.ramp_type for r in recs])
    return out


def prepare(arc: str, root: Path) -> dict:
    """Picklable arc payload: intervals with their reader-level codes, ramps, thruster epochs, station sites."""
    import spiceypy as spice
    from lunar_od import station_time as ST
    from lunar_od.dsn_stations import dsn_station_itrf93
    from lunar_od.tnf_doppler import form_count_intervals
    from lunar_od.trk234 import read_tnf_file
    cfg = ARCS[arc]
    year, doy = cfg["day"]
    day = date(year, 1, 1) + timedelta(days=doy - 1)
    et0 = float(spice.str2et(day.strftime("%Y-%m-%dT00:00:00")))
    tnf = read_tnf_file(root / cfg["tnf"])
    intervals, tally = form_count_intervals(tnf.phases, cfg["scid"], count_time_s=COUNT_TIME_S)
    stations = {dss: _station_name(dss) for dss in sorted({iv.station for iv in intervals})}
    known = {d: n for d, n in stations.items() if n is not None}
    r_ecef = {n: dsn_station_itrf93(n, et0)[0] for n in known.values()}
    sites = {n: ST.Site.from_itrf_m(r) for n, r in r_ecef.items()}
    ramps = _ramp_tables(tnf, cfg["scid"], known, et0, sites)
    rows = []
    for iv in intervals:
        codes = list(iv.codes)
        name = stations[iv.station]
        if name is None:
            rows.append(Interval(f"DSS-{iv.station}", "", math.nan, math.nan, math.nan,
                                 codes + ["STATION_NOT_IN_TABLE"]))
            continue
        if (iv.start.year, iv.start.doy) != (year, doy):
            codes.append("OUTSIDE_WINDOW")
        ta, tb = ST.utc_to_tdb_seconds([iv.start.calendar(), iv.end.calendar()], et0, sites[name])
        # the transmit epoch t1 precedes t_a by the round-trip light time (< 3 s at the Moon): the ramp table
        # must start at least RAMP_LEAD_S before the interval
        if name not in ramps or ta - RAMP_LEAD_S < ramps[name]["epochs"][0]:
            codes.append("NO_RAMP")
        obs = iv.range_rate_mps(ramps[name]["reference_hz"]) if name in ramps else math.nan
        y, mo, d, s = iv.start.calendar()
        rows.append(Interval(name, f"{y:04d}-{mo:02d}-{d:02d}T{_hms(s)}", float(ta), float(tb), obs, codes))
    return dict(arc=arc, naif=cfg["naif"], scid=cfg["scid"], et0=et0, day=day.isoformat(),
                intervals=[vars(r) for r in rows], ramps=ramps, sample_tally=tally,
                counts_by_type={str(k): v for k, v in tnf.counts_by_type.items()},
                r_ecef={n: r.tolist() for n, r in r_ecef.items()},
                thruster_events=_thruster_events(root / cfg["thr"], et0), root=str(root))


def _hms(s: float) -> str:
    h, rem = divmod(float(s), 3600.0)
    m, sec = divmod(rem, 60.0)
    return f"{int(h):02d}:{int(m):02d}:{sec:06.3f}"


class GrailProblem(F2.Problem):
    """phase_f2_lro_od.Problem's dynamics and FD sensitivities with GRAIL Doppler rows; parameters
    [x0 (6), K_SRP, C_T, S_T]. ``use`` selects the interval indices that enter the residual."""

    def __init__(self, payload: dict, use: list[int], t_epoch: float, t_end: float):
        import dataclasses
        import spiceypy as spice
        from lunar_od import relativistic_light_time as R
        from lunar_od.ephemeris import sample_moon_centered_ephemeris
        from lunar_od.gravity_model_loader import load_lunar_gravity_model
        from lunar_od.project_paths import gravity_data_root
        load_kernels(Path(payload["root"]))
        self.payload, self.use = payload, list(use)
        self.nmax, self.n_emp, self.grid_s = 300, 2, F2.QUALIFIED_GRID_S
        self.numerics = F2._numerics_for_backend("trf")
        self.rtol, self.atol = self.numerics["rtol"], self.numerics["atol"]
        self.emp_fd_step = self.numerics["emp_fd_step"]
        self.pool, self.R = None, R
        self.setup = SimpleNamespace(et0=payload["et0"])
        self.t_epoch, self.t_end = float(t_epoch), float(t_end)
        self.grid = np.arange(self.t_epoch, self.t_end + self.grid_s, self.grid_s)
        self.eph = sample_moon_centered_ephemeris(payload["et0"], np.arange(self.t_epoch - 600.0,
                                                                            self.t_end + 600.0, 60.0))
        self.mu_e = float(spice.bodvrd("399", "GM", 1)[1][0]) * 1e9
        self.mu_s = float(spice.bodvrd("10", "GM", 1)[1][0]) * 1e9
        model = load_lunar_gravity_model(gravity_data_root() / "gl1800f" / "jggrx_1800f_sha.tab", nmax=300, mmax=300)
        self.model = dataclasses.replace(model, frame="MOON_PA_DE440")
        self.mu_m = float(self.model.mu_m3_s2)
        self.beph = R.BarycentricEphemeris(payload["et0"])
        self._links = {}

    def link(self, name: str):
        """(station state, site, media, media site, uplink ramp) of one station, built once."""
        if name not in self._links:
            self._links[name] = _build_link(self, name)
        return self._links[name]

    def propagate(self, x0, k, t_eval=None, sensitivity=True, emp=None):
        if emp is not None:
            emp = np.concatenate([np.asarray(emp, float), np.zeros(4 - len(emp))])
        return super().propagate(x0, k, t_eval=t_eval, sensitivity=sensitivity, emp=emp)

    def emp_of(self, p):
        return np.asarray(p[7:9], float)

    @property
    def n_par(self) -> int:
        return N_PAR

    def computed_doppler(self, hist, partials=True, idx=None, sc=None):
        """Counted Doppler [m/s] of the selected intervals, partials (9 columns) and the endpoint solutions."""
        if idx is None and self.pool is not None:
            return _parallel_measure(self, hist, partials)
        R = self.R
        sc = F2._spacecraft_history(self.grid, hist, self.n_emp) if sc is None else sc
        comp, jac, t1 = [], [], []
        for i in (self.use if idx is None else idx):
            iv = self.payload["intervals"][i]
            state, site, media, media_site, ramp = self.link(iv["station"])
            val, part, (a, b) = R.counted_doppler(0.5 * (iv["t_a"] + iv["t_b"]), COUNT_TIME_S, state, sc, self.beph,
                                                  R.DSN_LIGHT_TIME_MODEL, with_partial=partials, site=site,
                                                  media=media, media_site=media_site, uplink_ramp=ramp)
            comp.append(val)
            t1.append((a.t1_s, b.t1_s))
            if partials:
                jac.append(part)
        return np.array(comp), (np.array(jac) if partials else None), t1

    def residual(self, p, partials=True):
        hist = self.fd_history(p[:6], p[6], self.emp_of(p)) if partials else self.propagate_p(p)
        comp, jac, _ = self.computed_doppler(hist, partials)
        w = F2.SIGMA_M / SIGMA_DOP_MPS
        obs = np.array([self.payload["intervals"][i]["obs"] for i in self.use])
        return (obs - comp) * w, (jac * w if partials else None), hist

    def attach_pool(self, workers: int) -> None:
        from concurrent.futures import ProcessPoolExecutor
        self.pool = ProcessPoolExecutor(workers, initializer=_worker_init,
                                        initargs=(self.payload, self.use, self.t_epoch, self.t_end))


def _build_link(pb: GrailProblem, name: str):
    from lunar_od import relativistic_light_time as R
    from lunar_od import station_time as ST
    from lunar_od.dsn_stations import dsn_station
    from lunar_od.media import MediaModel, MediaSite
    from lunar_od.two_way_range import make_exact_sxform_station_state_provider
    et0 = pb.payload["et0"]
    station = dsn_station(name, et0, sigma_range_m=1.0, sigma_angle_rad=1e-3)
    t_eph = pb.eph.t_ephem_s
    provider = make_exact_sxform_station_state_provider(station, et0, t_eph, pb.eph.earth_pos_m, pb.eph.earth_vel_mps)
    state = R.exact_epoch_station_state(lambda t: np.asarray(provider.state(t), float), et0, t_eph,
                                        pb.eph.earth_pos_m, pb.eph.earth_vel_mps)
    ramp = pb.payload["ramps"][name]
    uplink = R.UplinkRamp(tuple(ramp["epochs"]), tuple(ramp["freqs"]), tuple(ramp["rates"]), ramp["reference_hz"])
    media = MediaModel.for_link(ramp["reference_hz"], 240.0 / 221.0)
    return state, ST.Site.from_itrf_m(station.r_ecef_m), media, MediaSite.from_station(station), uplink


_W: dict = {}


def _worker_init(payload, use, t_epoch, t_end):
    import warnings
    warnings.simplefilter("ignore")
    pb = GrailProblem(payload, use, t_epoch, t_end)
    _W["pb"] = pb
    F2._WORKER["pb"] = pb       # phase_f2_lro_od._worker_propagate runs the FD propagations


def _worker_measure(task):
    hist, idx, partials = task
    comp, jac, t1 = _W["pb"].computed_doppler(hist, partials, idx=idx)
    return comp, jac, t1


def _parallel_measure(pb: GrailProblem, hist, partials: bool):
    chunks = [pb.use[k:k + F2.MEASURE_CHUNK] for k in range(0, len(pb.use), F2.MEASURE_CHUNK)]
    parts = list(pb.pool.map(_worker_measure, [(hist, c, partials) for c in chunks]))
    comp = np.concatenate([c for c, _, _ in parts])
    jac = np.concatenate([j for _, j, _ in parts]) if partials else None
    return comp, jac, [x for _, _, t in parts for x in t]
