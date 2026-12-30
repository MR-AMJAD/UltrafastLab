import math
import unittest
import warnings

import numpy as np

from ultrafastlab import Pulse, PulseField, SamplingError, SamplingWarning, SpectralPhase, TimeGrid, suggest_grid


class Sampled(unittest.TestCase):
    def test_envelope_equals_the_pulse(self):
        for shape in ("gaussian", "sech2"):
            for fwhm in (20, 50, 333):
                p = Pulse(shape, fwhm, 900, 2)
                f = PulseField.from_pulse(p)
                np.testing.assert_allclose(f.power_w / p.peak_power_w, p.power_w(f.grid.t) / p.peak_power_w, atol=1e-9)
                self.assertAlmostEqual(f.fwhm_fs / fwhm, 1, places=5)
                self.assertEqual(f.status, "ok")

    def test_round_trip_through_time(self):
        f = PulseField.from_pulse(Pulse("sech2", 40, 800), phase=SpectralPhase(500, 2000))
        g = PulseField.from_envelope(f.grid.t, f.envelope, 800)
        np.testing.assert_allclose(g.spectrum, f.spectrum, atol=1e-12 * np.abs(f.spectrum).max())

    def test_spectral_axes_hold_the_same_energy(self):
        f = PulseField.from_pulse(Pulse("gaussian", 12, 800, 3))
        for axis, digits in (("rad/fs", 9), ("THz", 9), ("nm", 3)):
            x, s = f.spectral_density(axis)
            self.assertTrue(np.all(np.diff(x) > 0))
            self.assertAlmostEqual(float(np.sum((s[1:] + s[:-1]) / 2 * np.diff(x))), 3, places=digits)
        x, s = f.spectral_density("nm")
        self.assertLess(x[np.argmax(s)], 800)                               # Jacobian
        with self.assertRaises(ValueError):
            f.spectral_density("eV")

    def test_linear_chirp_sign(self):
        for sign in (1, -1):
            t, nu = PulseField.from_pulse(Pulse("gaussian", 50, 1030), phase=SpectralPhase(sign * 3000)).instantaneous_frequency()
            self.assertGreater(sign * (nu[-2] - nu[1]), 0)

    def test_group_delay_shifts_the_pulse(self):
        f = PulseField.from_pulse(Pulse("gaussian", 50, 1030), phase=SpectralPhase(gd_fs=123))
        self.assertAlmostEqual(f.moments()["mean_fs"], 123, places=6)

    def test_energy_scaling(self):
        f = PulseField.from_pulse(Pulse("gaussian", 50, 1030)).with_energy("2 uJ")
        self.assertAlmostEqual(f.energy_nj, 2000)

    def test_spectral_phase_is_returned(self):
        f = PulseField.from_pulse(Pulse("gaussian", 50, 1030), phase=SpectralPhase(3000, 5000))
        w, p = f.spectral_phase()
        np.testing.assert_allclose(p, SpectralPhase(3000, 5000).phase_at(w), atol=1e-8)


class Checks(unittest.TestCase):
    def test_wrap_around_is_found_even_beyond_two_pi(self):
        p = Pulse("gaussian", 30, 800)
        for gdd in (3000, 7000, 14000, 28000):
            with warnings.catch_warnings(record=True) as seen:
                warnings.simplefilter("always")
                f = PulseField.from_pulse(p, TimeGrid(256, 1.5), SpectralPhase(gdd))
            self.assertEqual(f.status, "unreliable", gdd)
            self.assertTrue(any(issubclass(w.category, SamplingWarning) for w in seen))
            with self.assertRaises(SamplingError):
                PulseField.from_pulse(p, TimeGrid(256, 1.5), SpectralPhase(gdd), strict=True)

    def test_compensated_pulse_is_ok_again(self):
        p, d = Pulse("gaussian", 30, 800), SpectralPhase(3000)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            f = PulseField.from_pulse(p, TimeGrid(256, 1.5), d)
        self.assertEqual(f.apply(-d).status, "ok")

    def test_suggested_grid_is_large_enough(self):
        for shape in ("gaussian", "sech2"):
            for phase in (SpectralPhase(20000), SpectralPhase(0, 100000), SpectralPhase(-500, 3000, 2e6)):
                p = Pulse(shape, 30, 1030)
                self.assertNotEqual(PulseField.from_pulse(p, phase=phase).status, "unreliable", (shape, phase))

    def test_limits(self):
        with self.assertRaises(SamplingError):
            suggest_grid(Pulse("gaussian", 20, 800), SpectralPhase(1e9))
        for bad in ((15, 1), (17, 1), (64, 0), (64.5, 1), (True, 1)):
            with self.assertRaises(ValueError):
                TimeGrid(*bad)

    def test_bad_arrays(self):
        t = TimeGrid(64, 1.0).t
        for args in ((t, np.zeros(64)), (t + 0.4, np.ones(64)), (t, np.full(64, math.nan)), (t[:-1], np.ones(64))):
            with self.assertRaises(ValueError):
                PulseField.from_envelope(*args, 800)
        with self.assertRaises(ValueError):
            PulseField.from_pulse(Pulse("gaussian", 50, 800)).apply(np.zeros(3))


if __name__ == "__main__":
    unittest.main()
