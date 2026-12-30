import importlib.util
import math
import unittest
import warnings
from unittest import mock

from ultrafastlab import Excitation, Pulse, PulseField, SpectralPhase, TimeGrid, compare, concentration, focal, shape_factor

ALL = ("pulse energy", "average power", "repetition rate")
HAS_FOCUS = importlib.util.find_spec("threephotonsim") is not None


class Temporal(unittest.TestCase):
    def test_first_order_does_not_see_the_pulse_length(self):
        p = Pulse("sech2", 50, 1300)
        f = PulseField.from_pulse(p, phase=SpectralPhase(4000, 20000))
        self.assertAlmostEqual(concentration(f, 1), 1)
        self.assertAlmostEqual(compare(Excitation(p, 1), Excitation(f, 1), 1, ALL)["relative_excitation"], 1)

    def test_table_of_the_documentation(self):
        a, b = Pulse("sech2", 50, 1300, 2), Pulse("sech2", 100, 1300, 2)
        for n in (2, 3):
            self.assertAlmostEqual(compare(Excitation(a, 10), Excitation(b, 10), n, ALL)["relative_excitation"], 2.0 ** (1 - n))
            c = Excitation(Pulse("sech2", 50, 1300, 4), 5)
            self.assertAlmostEqual(compare(Excitation(a, 10), c, n, "average power")["relative_excitation"], 2.0 ** (n - 1))
            c = Excitation(Pulse("sech2", 50, 1300, 1), 10)
            self.assertAlmostEqual(compare(Excitation(a, 10), c, n, "repetition rate")["relative_excitation"], 2.0 ** -n)

    def test_sampled_and_exact_agree(self):
        for shape in ("gaussian", "sech2"):
            p = Pulse(shape, 45, 800)
            for n in (2, 3):
                self.assertAlmostEqual(shape_factor(PulseField.from_pulse(p), n), shape_factor(p, n), places=5)

    def test_energy_scale_does_not_change_the_concentration(self):
        f = PulseField.from_pulse(Pulse("gaussian", 45, 800))
        self.assertAlmostEqual(concentration(f, 3) / concentration(f.with_energy(17), 3), 1)

    def test_overlapping_pulses_are_refused(self):
        with self.assertRaisesRegex(ValueError, "overlap"):
            Excitation(Pulse("gaussian", "2 ps", 800), 100000)

    def test_worst_status_is_reported(self):
        p = Pulse("gaussian", 30, 800)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            bad = Excitation(PulseField.from_pulse(p, TimeGrid(256, 1.5), SpectralPhase(3000)), 1)
        for pair in ((bad, Excitation(p, 1)), (Excitation(p, 1), bad)):
            self.assertEqual(compare(*pair, 2, ALL)["numerical_status"], "unreliable")

    def test_false_condition_is_refused(self):
        a, b = Excitation(Pulse("gaussian", 50, 800, 1), 10), Excitation(Pulse("gaussian", 50, 800, 2), 10)
        for held in ("pulse energy", "average power", ("repetition rate", "average power"), "wavelength", ()):
            with self.assertRaises(ValueError):
                compare(a, b, 2, held)
        for order in (0, 4, 2.5, True):
            with self.assertRaises(ValueError):
                compare(a, a, order, ALL)


class Spatial(unittest.TestCase):
    def test_only_matching_factors(self):
        e = Excitation(Pulse("gaussian", 50, 1300), 1)
        g3, g2 = focal.scalar_gaussian(1, 1300, 3), focal.scalar_gaussian(1, 1300, 2)
        f3 = focal.scalar_gaussian(1, 1300, 3, kind="focus")
        v3 = focal.SpatialFactor(3, 1.0, "um^-3", "vectorial", "volume", {})
        self.assertEqual(compare(e, e, 3, ALL, (g3, g3))["spatial_factor"], 1)
        for pair in ((g3, f3), (g2, g2), (g3, v3)):
            with self.assertRaises(ValueError):
                compare(e, e, 3, ALL, pair)
        for pair in ((1.0, 1.0), g3, (g3, 2.0), 3):
            with self.assertRaises(TypeError):
                compare(e, e, 3, ALL, pair)

    def test_direction_and_size(self):
        e = Excitation(Pulse("gaussian", 50, 1300), 1)
        a, b = (focal.scalar_gaussian(w, 1300, 3) for w in (1, 2))
        self.assertAlmostEqual(compare(e, e, 3, ALL, (a, b))["relative_excitation"], 1 / 4)
        self.assertAlmostEqual(focal.scalar_gaussian(2, 1300, 1, kind="focus").value, 2 / (math.pi * 4))      # peak = 2 P / (pi w^2)

    def test_scaling_with_the_waist(self):
        a, b = (focal.scalar_gaussian(w, 1300, 3).value for w in (1, 2))
        self.assertAlmostEqual(a / b, 4)                                     # w^4 more volume, w^6 less h^3, h0^2 zR = w^-2
        a, b = (focal.scalar_gaussian(w, 1300, 2).value for w in (1, 2))
        self.assertAlmostEqual(a / b, 1)
        self.assertEqual(focal.scalar_gaussian("2 um", 1300, 2).value, b)

    def test_refused(self):
        for call in (lambda: focal.scalar_gaussian(0.3, 1300, 3), lambda: focal.scalar_gaussian(1, 1300, 1), lambda: focal.scalar_gaussian(1, 1300, 3, kind="area"),
                     lambda: focal.scalar_gaussian(1, 1300, 3, 0.5)):
            with self.assertRaises(ValueError):
                call()

    def test_missing_package_is_named(self):
        with mock.patch.dict("sys.modules", {"threephotonsim": None}), self.assertRaisesRegex(ImportError, "0.9.1"):
            focal.vectorial(0.5, 1300, 3)

    @unittest.skipUnless(HAS_FOCUS, "threephotonsim is not installed")
    def test_old_version_is_refused(self):
        with mock.patch("threephotonsim.__version__", "0.9.0"), self.assertRaisesRegex(ImportError, "too old"):
            focal.vectorial(0.5, 1300, 3)

    @unittest.skipUnless(HAS_FOCUS, "threephotonsim is not installed")
    def test_vectorial_focus(self):
        focus = [focal.vectorial(0.8, 1300, n, pupil_fill=0.8, kind="focus").value for n in (1, 3)]
        self.assertAlmostEqual(focus[1] / focus[0] ** 3, 1)
        a = focal.vectorial(0.8, 1300, 3, pupil_fill=0.8, polarization="circular", nodes=(16, 12, 12))
        b = focal.vectorial(0.8, 1300, 3, pupil_fill=0.8, polarization="circular", nodes=(16, 12, 12), phase=lambda r, p: 0 * r)
        self.assertAlmostEqual(a.value / b.value, 1, places=9)               # the symmetric short cut equals the full sum
        # low NA, pupil filled to its edge by a Gaussian beam: h = 2 (1 - 1/e)^2 pi NA^2 / lambda^2 at the focus
        water = focal.vectorial(0.1, 1300, 1, n_medium=1.333, kind="focus").value
        self.assertAlmostEqual(water / (2 * (1 - math.exp(-1)) ** 2 * math.pi * (0.1 / 1.3) ** 2), 1, places=2)
        x, y = (focal.vectorial(0.8, 1300, 3, pupil_fill=0.8, polarization=p, nodes=(16, 12, 12)).value for p in "xy")
        self.assertAlmostEqual(x / y, 1, places=9)
        self.assertLess(x, a.value * 1.2)


if __name__ == "__main__":
    unittest.main()
