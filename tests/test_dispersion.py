import math
import unittest

import numpy as np

from ultrafastlab import (Material, PendingDataError, Pulse, PulseField, RangeError, Slab, SpectralPhase, Stack, UserMaterial, broadened_fwhm, chirp_rate, compensation,
                          gdd_from_broadening, material, material_names)
from ultrafastlab.units import UnitError


class Materials(unittest.TestCase):
    def test_every_entry_is_documented(self):
        for name in material_names():
            m = material(name)
            for text in (m.source, m.checked, m.status):
                self.assertGreater(len(text), 10, name)
            self.assertIsNotNone(m.temperature_c)

    def test_range_is_never_extended(self):
        m = material("water")
        for lam in (181.9, 1129.1, 5000):
            for call in (m.index, m.dispersion, m.beta_derivatives):
                with self.assertRaises(RangeError):
                    call(lam)
        with self.assertRaises(RangeError):
            m.index(np.array([800, 1300]))
        with self.assertRaises(RangeError):
            Slab("water", 1).phase_at(np.zeros(3), 1300)

    def test_pending_and_unknown(self):
        for name in ("BK7", "SF10", "air", "sapphire", "sapphire o", "sapphire e", "unobtainium"):
            with self.assertRaises(PendingDataError):
                material(name)

    def test_user_material(self):
        m = UserMaterial("glass", 1030, "300 fs2/cm", 40)
        self.assertEqual(Slab(m, 10).coefficients(1030).gdd_fs2, 300)
        self.assertIn("not verified", m.status)
        self.assertTrue(math.isnan(Slab(m, 1).group_delay_fs(1030)))
        with self.assertRaises(RangeError):
            Slab(m, 10).coefficients(1000)
        self.assertGreater(PulseField.from_pulse(Pulse("gaussian", 30, 1030), phase=Slab(m, 30)).fwhm_fs, 30)

    def test_user_sellmeier(self):
        s = material("fused silica")
        m = Material("copy", s.B, s.resonance_um, (300, 2000))
        self.assertEqual(m.beta_derivatives(800), s.beta_derivatives(800))
        for bad in (((1,), (0.1, 0.2), (300, 2000)), ((1,), (0.5,), (300, 2000)), ((1,), (0.1,), (2000, 300)), ((math.nan,), (0.1,), (300, 2000))):
            with self.assertRaises(ValueError):
                Material("bad", *bad)

    def test_index_at_the_sodium_line(self):
        self.assertAlmostEqual(material("fused silica").index(587.6), 1.45846, places=5)
        self.assertAlmostEqual(material("calcium fluoride").index(587.6), 1.43385, places=5)

    def test_index_array_and_group_index(self):
        m = material("fused silica")
        np.testing.assert_allclose(m.index(np.array([800.0, 1300.0])), [m.index(800), m.index(1300)])
        h = 0.01
        self.assertAlmostEqual(m.group_index(800), m.index(800) - 800 * (m.index(800 + h) - m.index(800 - h)) / (2 * h), places=8)


class Phases(unittest.TestCase):
    def test_sum_and_order(self):
        s = Stack(Slab("fused silica", 4), Slab("calcium fluoride", 6), SpectralPhase(-100, 5))
        a, b = Slab("fused silica", 4).coefficients(800), Slab("calcium fluoride", 6).coefficients(800)
        c = s.coefficients(800)
        self.assertAlmostEqual(c.gdd_fs2, a.gdd_fs2 + b.gdd_fs2 - 100)
        self.assertAlmostEqual(c.tod_fs3, a.tod_fs3 + b.tod_fs3 + 5)
        w = np.linspace(-0.1, 0.1, 9)
        np.testing.assert_allclose(s.phase_at(w, 800), Stack(*reversed(s.elements)).phase_at(w, 800), atol=1e-10)

    def test_taylor_series_approaches_the_full_phase(self):
        w = np.linspace(-0.08, 0.08, 9)
        m = material("calcium fluoride")
        full = Slab(m, 10).phase_at(w, 1030)
        errors = [np.abs(Slab(m, 10, order=k).phase_at(w, 1030) - full).max() for k in (2, 3, 4)]
        self.assertGreater(errors[0], 5 * errors[1])
        self.assertGreater(errors[1], 5 * errors[2])
        self.assertLess(errors[2], 5e-3)

    def test_group_delay_is_the_slope_of_the_phase(self):
        p, w = SpectralPhase(400, -3000, 20000, 15), np.linspace(-0.2, 0.2, 4001)
        np.testing.assert_allclose(np.gradient(p.phase_at(w), w)[1:-1], p.group_delay(w)[1:-1], atol=1e-3)

    def test_thickness_is_additive(self):
        w = np.linspace(-0.2, 0.2, 11)
        np.testing.assert_allclose(Slab("water", 3).phase_at(w, 800) + Slab("water", 4).phase_at(w, 800), Slab("water", 7).phase_at(w, 800), atol=1e-9)

    def test_compensation(self):
        s = Slab("fused silica", 25)
        c = compensation(s, 800, (2, 3, 4)) + s.coefficients(800)
        for v in c.as_dict().values():
            self.assertAlmostEqual(v, 0)
        self.assertEqual(compensation(s, 800).tod_fs3, 0)
        p = Pulse("gaussian", 40, 800)
        f = PulseField.from_pulse(p, phase=s).apply(compensation(s, 800, (2, 3)))
        self.assertAlmostEqual(f.fwhm_fs, 40, places=3)
        with self.assertRaises(ValueError):
            compensation(s, 800, (1, 2))

    def test_spectrum_outside_the_range_is_refused(self):
        with self.assertRaises(RangeError):
            PulseField.from_pulse(Pulse("gaussian", 15, 1100), phase=Slab("water", 1))

    def test_formulas(self):
        self.assertAlmostEqual(broadened_fwhm(50, gdd_from_broadening(50, 130)), 130)
        self.assertEqual(broadened_fwhm(50, 1000), broadened_fwhm(50, -1000))
        self.assertGreater(chirp_rate(50, 100), 0)
        with self.assertRaises(ValueError):
            gdd_from_broadening(50, 40)

    def test_bad_input(self):
        for call, kind in ((lambda: Slab("fused silica", -1), ValueError), (lambda: Slab("fused silica", 1, order=5), ValueError), (lambda: SpectralPhase("3 fs"), UnitError),
                           (lambda: Stack("glass"), TypeError), (lambda: Slab("fused silica", "1 fs"), UnitError)):
            with self.assertRaises(kind):
                call()


if __name__ == "__main__":
    unittest.main()
