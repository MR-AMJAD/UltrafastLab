"""Moments of strongly dispersed pulses: right on the automatic grid, or reported as unresolved."""
import json
import math
import sys
import unittest
import warnings
from pathlib import Path

import numpy as np

from ultrafastlab import Pulse, PulseField, SamplingError, Slab, SpectralPhase, TimeGrid, Stack, material, refine, suggest_grid
from ultrafastlab.field import MAX_SAMPLES, MAX_TAIL_SAMPLES

ROOT = Path(__file__).resolve().parents[1]
T = 40 / (2 * math.log(1 + math.sqrt(2)))                                                   # sech^2(t / T) of 40 fs FWHM
W01 = Pulse("sech2", 40, 900), SpectralPhase(fod_fs4=2e6)
VARIANCE = math.pi ** 2 * T ** 2 / 12 + (2e6 / 6) ** 2 * 31 / (21 * T ** 6)                 # closed form for pure fourth order


def quiet(*args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return PulseField.from_pulse(*args, **kwargs)


class Moments(unittest.TestCase):
    def test_reviewed_case_is_right_on_the_automatic_grid(self):
        f = PulseField.from_pulse(W01[0], phase=W01[1])
        m = f.moments()
        self.assertLess(abs(m["rms_fs"] ** 2 / VARIANCE - 1), 1e-9)
        self.assertEqual((m["status"], f.status), ("converged", "ok"))

    def test_grid_of_the_earlier_version_is_no_longer_ok(self):
        f = quiet(W01[0], TimeGrid(8192, 40 / 24), W01[1])
        m = f.moments()
        self.assertAlmostEqual(1 - m["rms_fs"] ** 2 / VARIANCE, 1.323e-4, delta=1e-7)       # variance
        self.assertAlmostEqual(1 - m["rms_fs"] / math.sqrt(VARIANCE), 6.62e-5, delta=1e-7)  # rms width: half of it
        self.assertEqual((m["status"], f.status), ("unresolved", "caution"))
        self.assertEqual(f.summary()["rms_status"], "unresolved")
        self.assertLess(abs(f.spectral_moments()["rms_fs"] ** 2 / VARIANCE - 1), 1e-9)      # does not need the long window
        self.assertAlmostEqual(f.fwhm_fs, PulseField.from_pulse(*W01[:1], phase=W01[1]).fwhm_fs, places=3)

    def test_both_ways_agree_for_materials_and_arrays(self):
        p, path = Pulse("sech2", 30, 1030), Stack(Slab("fused silica", 30), SpectralPhase(200, -9000, 1e5, 40))
        g = suggest_grid(p, path)
        for f in (PulseField.from_pulse(p, g, path), PulseField.from_pulse(p, g).apply(path.phase_at(g.offset, 1030)),
                  PulseField.from_pulse(p, g).apply(Slab("fused silica", 30)).apply(path.elements[1])):
            a, b = f.moments(), f.spectral_moments()
            for k in ("mean_fs", "rms_fs", "skewness"):
                self.assertAlmostEqual(a[k], b[k], places=6)
            self.assertEqual(a["status"], "converged")

    def test_group_delay_of_a_slab_is_the_slope_of_its_phase(self):
        s, w, h = Slab("fused silica", 10), np.linspace(-0.5, 0.5, 11), 1e-5
        np.testing.assert_allclose(s.group_delay_at(w, 1030), (s.phase_at(w + h, 1030) - s.phase_at(w - h, 1030)) / (2 * h), atol=1e-4)
        self.assertEqual(s.group_delay_at(np.array([-1.7]), 1030)[0], 0)                    # beyond the material range

    def test_samples_that_stop_too_early(self):
        t = TimeGrid(128, 5.0).t
        self.assertEqual(PulseField.from_envelope(t, 1 / np.cosh(t / 40), 900).moments()["status"], "unresolved")
        self.assertEqual(PulseField.from_envelope(t, 1 / np.cosh(t / 14), 900).moments()["status"], "converged")

    def level(self, f, code):
        return next(c.level for c in f.moment_checks if c.code == code)

    def test_every_check_works_alone(self):
        short, coarse = quiet(W01[0], TimeGrid(8192, 40 / 24), W01[1]), quiet(W01[0], TimeGrid(32768, 40 / 3), W01[1])
        for code in ("temporal moments", "temporal skewness", "ends of the time window"):
            self.assertNotEqual(self.level(short, code), "ok", code)
        self.assertEqual(self.level(short, "ends of the spectrum"), "ok")
        self.assertNotEqual(self.level(coarse, "ends of the spectrum"), "ok")
        self.assertEqual(coarse.moments()["status"], "unresolved")


class Limits(unittest.TestCase):
    def test_grid_stays_bounded_and_the_result_says_so(self):
        p, phase = Pulse("sech2", 30, 900), SpectralPhase(fod_fs4=2e7)
        g = suggest_grid(p, phase)
        self.assertLessEqual(g.samples, MAX_TAIL_SAMPLES)
        self.assertEqual(quiet(p, g, phase).moments()["status"], "unresolved")

    def test_ordinary_pulses_keep_small_grids(self):
        for shape in ("gaussian", "sech2"):
            self.assertLessEqual(suggest_grid(Pulse(shape, 40, 800), Slab("fused silica", 20)).samples, 2048)

    def test_refine(self):
        r = refine(*W01)
        self.assertEqual((r["status"], r["reasons"], len(r["rows"])), ("converged", [], 4))
        r = refine(*W01, grid=TimeGrid(8192, 40 / 24))
        self.assertEqual(r["status"], "unresolved")
        self.assertTrue(r["reasons"][0].startswith("used: temporal moments"))
        self.assertTrue(any("rms_change" in x for x in r["reasons"]))
        self.assertGreater(r["rows"][1]["rms_change"], 1e-5)
        r = refine(Pulse("gaussian", 40, 900), grid=TimeGrid(MAX_SAMPLES // 2, 40 / 24))    # nothing wrong, but the finest grid is not allowed
        self.assertEqual((r["status"], len(r["rows"])), ("unresolved", 3))
        self.assertIn("exceed", r["reasons"][-1])
        with self.assertRaises(ValueError):
            refine(*W01, tolerance=0)

    def test_strict_mode(self):
        with self.assertRaises(SamplingError):
            PulseField.from_pulse(W01[0], TimeGrid(1024, 40 / 24), W01[1], strict=True)


class WaterDispersion(unittest.TestCase):
    def test_range_with_a_second_source(self):
        self.assertEqual(material("water").dispersion_nm, (450, 800))
        for lam, level in ((780, "ok"), (1000, "caution")):
            self.assertEqual(PulseField.from_pulse(Pulse("gaussian", 100, lam), phase=Slab("water", 1)).status, level)


@unittest.skipUnless((ROOT / "validation" / "reliability_results.json").is_file(), "validation folder not present next to the tests")
class Record(unittest.TestCase):
    def test_record(self):
        sys.path.insert(0, str(ROOT))
        try:
            from validation import reliability
        finally:
            sys.path.remove(str(ROOT))
        d = json.loads((ROOT / "validation" / "reliability_results.json").read_text(encoding="utf-8"))
        limits = json.loads((ROOT / "validation" / "reliability_limits.json").read_text(encoding="utf-8"))
        self.assertTrue(all(d["passed"].values()))
        self.assertEqual(reliability.judge(d["rows"], limits), d["summary"])


if __name__ == "__main__":
    unittest.main()
