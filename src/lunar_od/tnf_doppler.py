"""Two-way counted Doppler from TRK-2-34 total-count phase (F5 WP5.5).

Input: the data type 17 samples of :mod:`lunar_od.trk234`. A sample reports phi_R(t) - phi_R(t_start), the
downlink carrier phase received at the station tag t (UTC) counted from the lock start t_start, in sky-level
cycles (TRK-2-34 Table 3-23, notes 33 and 36 [dsn820013trk234]). A count interval [t_a, t_b] of length Tc
whose two samples share t_start gives the received cycles exactly:

    N = phi_R(t_b) - phi_R(t_a)

Moyer (2000), chapter 13 [moyer2000descanso2], writes the ramped two-way Doppler observable as

    F2 = (M2 / Tc) * integral_{t3a}^{t3b} f_REF(t3) dt3 - N / Tc        (eqs. 13-33 and 13-34)

(Moyer's f_REF contains the ratio M2, eq. 13-9; here f_REF is the uplink-level frequency), with
N = M2 * integral_{t1a}^{t1b} f_T(t1) dt1 the cycles the station transmitted between the matching
transmit epochs, M2 the transponder ratio (240/221 at S band, read from the record). The DSN ODF uses a
constant reference f_REF = f_ref (TRK-2-18 Table 3-3b items 18-19 [dsn820013trk218]); WP5.5 checked this
reading against the GRAIL ODFs. The project's model :func:`lunar_od.relativistic_light_time.counted_doppler`
returns c/(2 Tc) (tau_b - tau_a) - c/(2 f_ref Tc) integral_{t1a}^{t1b} (f_T - f_ref) dt1 with tau = t3 - t1.
Since integral_{t1} f_T dt1 = f_ref (Tc - (tau_b - tau_a)) + integral_{t1} (f_T - f_ref) dt1, the observed
value of that same quantity is

    v = (c / 2) * (M2 f_ref Tc - N) / (M2 f_ref Tc)            [m/s equivalent]     (range_rate_mps)
    F2 = M2 f_ref - N / Tc                                     [Hz]                  (doppler_hz)

for any constant f_ref > 0, as long as the model uses the same f_ref. Both are formed from N exactly
(:class:`fractions.Fraction`) and rounded once.
"""
from __future__ import annotations

from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from fractions import Fraction

from lunar_od._scimeta import scientific_method, source
from lunar_od.constants import SPEED_OF_LIGHT_M_S
from lunar_od.exceptions import TrackingFileFormatError
from lunar_od.trk234 import RampRecord, TotalCountPhase, UtcTag

__all__ = ["CountInterval", "form_count_intervals", "station_ramps", "INVALID_FLAG", "PHASE_RESTART",
           "TWO_WAY_PREDICTS_MODE", "S_BAND", "CARRIER_IN_LOCK"]

TWO_WAY_PREDICTS_MODE = 2
S_BAND = 1
CARRIER_IN_LOCK = 4
#: an endpoint is not synchronised to the frequency and timing system or not in carrier lock
INVALID_FLAG = "INVALID_FLAG"
#: the two endpoints count from different lock starts, so their phase difference is not a cycle count
PHASE_RESTART = "PHASE_RESTART"


@dataclass(frozen=True)
class CountInterval:
    """One count interval [start, start + count_time_s] of one station's two-way phase."""

    station: int
    start: UtcTag
    count_time_s: float
    #: received cycles N in units of 2**-32 cycle, exact
    delta_phase_q32: int
    turnaround: Fraction
    codes: tuple[str, ...]

    def __post_init__(self) -> None:
        if self.count_time_s <= 0.0 or self.turnaround <= 0:
            raise ValueError("count time and turnaround ratio must be positive")

    @property
    def end(self) -> UtcTag:
        return self.start.shifted(self.count_time_s)

    @property
    def usable(self) -> bool:
        return not self.codes

    def _scaled_reference(self, reference_hz: float) -> Fraction:
        if not reference_hz > 0.0:
            raise ValueError("reference_hz must be positive")
        return self.turnaround * Fraction(reference_hz)

    @scientific_method("lunar_od.tnf_doppler.doppler_hz", operation="radiometrics.two_way_doppler.observed")
    @source("REF-MOYER2000DESCANSO2", where="eqs. (13-33), (13-34)", review="equation_read",
            note="constant reference frequency; M2 is written outside f_REF")
    def doppler_hz(self, reference_hz: float) -> float:
        """F2 = M2 f_ref - N / Tc [Hz] (module docstring)."""
        tc = Fraction(self.count_time_s)
        return float(self._scaled_reference(reference_hz) - Fraction(self.delta_phase_q32, 1 << 32) / tc)

    @scientific_method("lunar_od.tnf_doppler.range_rate_mps", operation="radiometrics.two_way_doppler.range_rate")
    @source("REF-MOYER2000DESCANSO2", where="eqs. (13-33), (13-34)", review="equation_read", relation="adapts",
            note="F2 scaled by c / (2 M2 f_ref); the scaling is a convention of this project")
    def range_rate_mps(self, reference_hz: float) -> float:
        """v = (c / 2) (M2 f_ref Tc - N) / (M2 f_ref Tc) [m/s equivalent] (module docstring)."""
        full = self._scaled_reference(reference_hz) * Fraction(self.count_time_s)
        n = Fraction(self.delta_phase_q32, 1 << 32)
        return float(Fraction(SPEED_OF_LIGHT_M_S) / 2 * (full - n) / full)


def _is_two_way(p: TotalCountPhase, spacecraft_id: int, band: int) -> str | None:
    """None when ``p`` is a two-way sample of the wanted spacecraft and band, else the reason it is not."""
    if p.spacecraft_id != spacecraft_id:
        return "OTHER_SPACECRAFT"
    if p.predicts_mode != TWO_WAY_PREDICTS_MODE or p.uplink_predicts_station != p.downlink_station:
        return "NOT_TWO_WAY"
    if p.uplink_band != band or p.downlink_band != band:
        return "OTHER_BAND"
    return None


def _endpoint_codes(a: TotalCountPhase, b: TotalCountPhase) -> tuple[str, ...]:
    codes = []
    if not (a.fts_synced and b.fts_synced and a.carrier_lock == CARRIER_IN_LOCK
            and b.carrier_lock == CARRIER_IN_LOCK):
        codes.append(INVALID_FLAG)
    if a.phase_start != b.phase_start:
        codes.append(PHASE_RESTART)
    return tuple(codes)


def _on_grid(tag: UtcTag, count_time_s: float) -> bool:
    return float(tag.seconds) % count_time_s == 0.0


@scientific_method("lunar_od.tnf_doppler.form_count_intervals", operation="radiometrics.two_way_doppler.count")
@source("REF-DSN820013TRK234", where="Appendix A, notes 33 and 36", review="equation_read",
        note="reported phase is phi_i - phi_start; a new phase start breaks the count")
def form_count_intervals(phases: Iterable[TotalCountPhase], spacecraft_id: int, *, count_time_s: float = 10.0,
                         band: int = S_BAND) -> tuple[list[CountInterval], dict[str, int]]:
    """Non-overlapping two-way count intervals whose endpoints are samples on the ``count_time_s`` grid.

    Returns the intervals of every station in (station, time) order, flagged intervals included, and the
    sample counts by selection outcome (``TWO_WAY`` and the reasons a sample is not used). A missing endpoint
    gives no interval.
    """
    if count_time_s <= 0.0:
        raise ValueError("count_time_s must be positive")
    tally: Counter[str] = Counter()
    grid: dict[int, dict[float, TotalCountPhase]] = {}
    for p in phases:
        reason = _is_two_way(p, spacecraft_id, band)
        tally[reason or "TWO_WAY"] += 1
        if reason is None and _on_grid(p.tag, count_time_s):
            per = grid.setdefault(p.downlink_station, {})
            key = p.tag.day_seconds()
            if key in per:
                raise TrackingFileFormatError(f"two samples of station {p.downlink_station} at {p.tag}")
            per[key] = p
    out: list[CountInterval] = []
    for station in sorted(grid):
        per = grid[station]
        for key in sorted(per):
            a, b = per[key], per.get(key + count_time_s)
            if b is None or b.tag.doy != a.tag.doy:
                continue
            ratio = Fraction(a.turnaround_numerator, a.turnaround_denominator)
            if ratio != Fraction(b.turnaround_numerator, b.turnaround_denominator):
                raise TrackingFileFormatError(f"turnaround ratio changes inside an interval at {a.tag}")
            out.append(CountInterval(station, a.tag, count_time_s, b.phase_q32 - a.phase_q32, ratio,
                                     _endpoint_codes(a, b)))
    return out, dict(sorted(tally.items()))


def station_ramps(ramps: Sequence[RampRecord], station: int, spacecraft_id: int,
                  band: int = S_BAND) -> list[RampRecord]:
    """The uplink ramp records of one station, time ordered; each starts a segment that lasts until the next.

    Fails closed on a zero (invalid) frequency, a non-finite rate or two records at the same tag."""
    mine = sorted((r for r in ramps if r.station == station and r.spacecraft_id == spacecraft_id and r.band == band),
                  key=lambda r: r.tag.day_seconds())
    for r in mine:
        if not r.frequency_hz > 0.0 or r.rate_hz_per_s != r.rate_hz_per_s:
            raise TrackingFileFormatError(f"invalid ramp record of station {station} at {r.tag}")
    keys = [r.tag.day_seconds() for r in mine]
    if any(b <= a for a, b in zip(keys, keys[1:])):
        raise TrackingFileFormatError(f"ramp records of station {station} are not strictly increasing in time")
    return mine
