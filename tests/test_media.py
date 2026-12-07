"""Phase C5-I: src/lunar_od/media.py and the media hooks of relativistic_light_time.

Qualification against Orekit (G2, G3) and the C5 survey (G4) is studies/phase17/scripts/phase_c5i_qualification.py.
"""
from __future__ import annotations

import math
import unittest

import numpy as np

from lunar_od import media as M
from tests.test_estimator_lm_consistency import _SKIP_REASON, _SPICE_OK


class FormulaTests(unittest.TestCase):
    def test_zhd_iers(self):
        # IERS 2010 eq. 9.11 at sea level, 45 deg, 1013.25 hPa
        self.assertAlmostEqual(M.zhd_iers(1013.25, math.radians(45.0), 0.0), 0.0022768 * 1013.25, places=12)
        self.assertGreater(M.zhd_iers(M.standard_pressure_hpa(1000.0), 0.6, 1000.0), 2.0)

    def test_mapping_functions_at_zenith_and_low_elevation(self):
        mh, mw = M.niell_mapping(math.pi / 2, math.radians(40.0), 0.0, 100.0)
        self.assertAlmostEqual(mh, 1.0, places=9)
        self.assertAlmostEqual(mw, 1.0, places=9)
        mh10, mw10 = M.niell_mapping(math.radians(10.0), math.radians(40.0), 0.0, 100.0)
        self.assertTrue(5.0 < mh10 < 6.0 and 5.0 < mw10 < 6.0)
        self.assertAlmostEqual(M.black_eisner_mapping(math.pi / 2), 1.001 / math.sqrt(1.002001), places=12)

    def test_niell_height_correction_and_hemispheres(self):
        el = math.radians(10.0)
        self.assertGreater(M.niell_mapping(el, 0.7, 2000.0, 50.0)[0], M.niell_mapping(el, 0.7, 0.0, 50.0)[0])
        # the southern hemisphere uses the season shifted by 183 days
        self.assertAlmostEqual(M.niell_mapping(el, -0.7, 0.0, 50.0 + 183.0)[0], M.niell_mapping(el, 0.7, 0.0, 50.0)[0],
                               places=12)

    def test_single_layer_and_iono(self):
        self.assertAlmostEqual(M.single_layer_mapping(math.pi / 2), 1.0, places=12)
        self.assertGreater(M.single_layer_mapping(math.radians(10.0)), 2.0)
        self.assertAlmostEqual(M.iono_delay_m(30.0, 8.4e9), 40.3e16 * 30.0 / 8.4e9 ** 2, places=15)
        self.assertEqual(M.default_vtec_tecu(2.0), 5.0)
        self.assertAlmostEqual(M.default_vtec_tecu(14.0), 30.0)

    def test_model_validation_and_metadata(self):
        with self.assertRaises(ValueError):
            M.MediaModel(mapping="GMF")
        with self.assertRaises(ValueError):
            M.MediaModel(vtec_tecu="IONEX")
        m = M.MediaModel(zwd_m=0.2, vtec_tecu=12.0)
        self.assertEqual(M.MediaModel.from_metadata(m.to_metadata()), m)


# Link frequencies used by the band-scaling tests (Hz): LRO S-band uplink with the 240/221 S-band turnaround,
# the class's X-band default (880/749), and a Ka-band uplink with the 3360/3599 Ka/Ka turnaround (DSN 810-005).
S_BAND = (2.0718e9, 240.0 / 221.0)
X_BAND = (7.2e9, 880.0 / 749.0)
KA_BAND = (34.3e9, 3360.0 / 3599.0)


class LinkFrequencyTests(unittest.TestCase):
    """The media model must carry the configured link frequencies (the ionosphere scales as 1/f^2)."""

    def test_for_link_sets_both_legs(self):
        for f_up, ratio in (S_BAND, X_BAND, KA_BAND):
            m = M.MediaModel.for_link(f_up, ratio)
            self.assertEqual(m.uplink_hz, f_up)
            self.assertEqual(m.downlink_hz, f_up * ratio)
        # X-band reproduces the class default to float64 round-off (the default multiplies before it divides)
        x = M.MediaModel.for_link(*X_BAND)
        self.assertEqual(x.uplink_hz, M.MediaModel().uplink_hz)
        np.testing.assert_allclose(x.downlink_hz, M.MediaModel().downlink_hz, rtol=4e-16, atol=0.0)

    def test_for_link_keeps_other_fields(self):
        m = M.MediaModel.for_link(*S_BAND, zwd_m=0.2, vtec_tecu=12.0)
        self.assertEqual((m.zwd_m, m.vtec_tecu), (0.2, 12.0))
        self.assertEqual(M.MediaModel.from_metadata(m.to_metadata()), m)

    def test_for_link_rejects_invalid_frequencies(self):
        for f_up, ratio in ((0.0, 1.0), (-2e9, 1.0), (float("nan"), 1.0), (2e9, 0.0), (2e9, float("inf"))):
            with self.assertRaises(ValueError):
                M.MediaModel.for_link(f_up, ratio)

    def test_counted_doppler_media_uses_the_configured_link(self):
        from lunar_od.config import Station
        from lunar_od.counted_doppler_ssb import _media_kwargs
        from lunar_od.radiometrics import BARYCENTRIC_DSN_MEDIA_COUNTED_DOPPLER_MODEL, RangeRatePhysicsConfig

        station = Station("Goldstone", 35.4267, -116.8900, 1000.0, (0, 0, 0), 2.0, 1e-4, 1e-4)
        for f_up, ratio in (S_BAND, X_BAND, KA_BAND):
            cfg = RangeRatePhysicsConfig(mode="two_way_counted_doppler", count_interval_s=60.0,
                                         counted_doppler_model=BARYCENTRIC_DSN_MEDIA_COUNTED_DOPPLER_MODEL,
                                         uplink_frequency_hz=f_up, turnaround_ratio=ratio)
            media = _media_kwargs(cfg, station)["media"]
            self.assertEqual((media.uplink_hz, media.downlink_hz), (f_up, f_up * ratio))

    def test_scenario_media_uses_the_configured_link(self):
        from lunar_od.radiometrics import RangeRatePhysicsConfig
        from lunar_od.scenarios import _default_media_model

        for f_up, ratio in (S_BAND, X_BAND, KA_BAND):
            rr = RangeRatePhysicsConfig(uplink_frequency_hz=f_up, turnaround_ratio=ratio)
            media = _default_media_model(rr)
            self.assertEqual((media.uplink_hz, media.downlink_hz), (f_up, f_up * ratio))


@unittest.skipUnless(_SPICE_OK, _SKIP_REASON)
class LegTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from lunar_od.spice_loader import load_spice_kernels
        load_spice_kernels()

    def test_group_and_phase(self):
        import spiceypy as spice
        et = float(spice.str2et("2027-03-08T12:00:00"))
        site = M.MediaSite(math.radians(35.4), math.radians(-116.9), 1000.0)
        up = np.asarray(spice.pxform("ITRF93", "J2000", et)) @ site.up_ecef
        g, p, el = M.MediaModel(vtec_tecu=20.0).leg_delays(site, et, up * 4e8, uplink=False)
        self.assertAlmostEqual(el, math.pi / 2, places=6)
        tropo = 0.5 * (g + p)
        iono = 0.5 * (g - p)
        self.assertAlmostEqual(iono, M.iono_delay_m(20.0, 7.2e9 * 880.0 / 749.0), places=9)
        self.assertTrue(2.0 < tropo < 2.5)
        g0, p0, _ = M.MediaModel(troposphere=False, vtec_tecu=None).leg_delays(site, et, up, uplink=True)
        self.assertEqual((g0, p0), (0.0, 0.0))

    def test_ionosphere_scales_with_the_link_band(self):
        """Delay ratio between two bands is (f_a / f_b)^2 on both legs (thin-shell 40.3 STEC / f^2)."""
        import spiceypy as spice
        et = float(spice.str2et("2027-03-08T12:00:00"))
        site = M.MediaSite(math.radians(35.4), math.radians(-116.9), 1000.0)
        los = (np.asarray(spice.pxform("ITRF93", "J2000", et)) @ site.up_ecef) * 4e8

        def iono(band, uplink):
            g, p, _ = M.MediaModel.for_link(*band, troposphere=False, vtec_tecu=20.0).leg_delays(
                site, et, los, uplink=uplink)
            return 0.5 * (g - p)

        for uplink in (True, False):
            x = iono(X_BAND, uplink)
            for band in (S_BAND, KA_BAND):
                f_x = X_BAND[0] if uplink else X_BAND[0] * X_BAND[1]
                f_b = band[0] if uplink else band[0] * band[1]
                # the delay is an exact 1/f^2 product; 1e-14 covers float64 round-off of the two divisions
                np.testing.assert_allclose(iono(band, uplink) / x, (f_x / f_b) ** 2, rtol=1e-14, atol=0.0)
        # S-band uplink delay is ~12 times the X-band one: the size of the defect this test guards
        self.assertGreater(iono(S_BAND, True) / iono(X_BAND, True), 12.0)


if __name__ == "__main__":
    unittest.main()
