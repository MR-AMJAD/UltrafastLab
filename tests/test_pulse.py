import math
import unittest

import numpy as np

from ultrafastlab import Pulse, bandwidth_nm, bandwidth_thz
from ultrafastlab.units import UnitError, read


class Units(unittest.TestCase):
    def test_text_with_units(self):
        self.assertAlmostEqual(read("0.1 ps", "fs"), 100)
        self.assertAlmostEqual(read("1.3 \u00b5m", "nm"), 1300)
        self.assertAlmostEqual(read("2 ps^2", "fs2"), 2e6)
        self.assertAlmostEqual(read("23 ps\u00b2/km", "fs2/mm"), 23)
        self.assertAlmostEqual(read("80 MHz", "MHz"), 80)
        self.assertAlmostEqual(read("-3 mJ", "nJ"), -3e6)

    def test_refused(self):
        for value, unit in (("3", "fs"), ("3 nm", "fs"), ("3 parsec", "nm"), ("three fs", "fs"), ("3 fs 4", "fs")):
            with self.assertRaises(UnitError):
                read(value, unit)
        for value in (None, True, 1j, math.nan, math.inf, [1]):
            with self.assertRaises(ValueError):
                read(value, "fs")


class Closed(unittest.TestCase):
    def test_energy_and_power(self):
        for shape in ("gaussian", "sech2"):
            p = Pulse(shape, 80, 1030, 4)
            t = np.linspace(-2000, 2000, 400001)
            self.assertAlmostEqual(np.sum(p.power_w(t)) * 0.01 * 1e-6, 4, places=9)
            self.assertAlmostEqual(float(p.power_w(40)) / p.peak_power_w, 0.5)
            self.assertAlmostEqual(p.average_power_mw("50 MHz"), 200)
            self.assertAlmostEqual(p.with_average_power(100, 20).energy_nj, 5)

    def test_literature_values(self):
        for shape, product in (("gaussian", 0.4413), ("sech2", 0.3148)):
            p = Pulse(shape, 100, 1030)
            self.assertAlmostEqual(p.fwhm_fs * p.bandwidth_thz * 1e-3, product, places=4)

    def test_bandwidth_conversion_is_exact_and_reversible(self):
        d = bandwidth_nm(60, 800)
        c, nu = 299792.458, 299792.458 / 800
        self.assertAlmostEqual(d, c / (nu - 30) - c / (nu + 30))
        self.assertAlmostEqual(bandwidth_thz(d, 800), 60)
        near = bandwidth_nm(60, 800, exact=False)
        self.assertAlmostEqual(near / d, 1 - (30 / nu) ** 2)
        self.assertAlmostEqual(bandwidth_thz(near, 800, exact=False), 60)

    def test_from_bandwidth(self):
        p = Pulse("sech2", 65, 1030)
        self.assertAlmostEqual(Pulse.from_bandwidth("sech2", p.bandwidth_nm, 1030).fwhm_fs, 65)
        self.assertAlmostEqual(Pulse.from_bandwidth("sech2", f"{p.bandwidth_thz!r} THz", 1030).fwhm_fs, 65)
        with self.assertRaises(ValueError):
            Pulse.from_bandwidth("sech2", "20 fs", 1030)

    def test_impossible(self):
        for call in (lambda: Pulse("box", 50, 800), lambda: Pulse("gaussian", 0, 800), lambda: Pulse("gaussian", 0.5, 800), lambda: bandwidth_nm(800, 800),
                     lambda: bandwidth_nm(-1, 800)):
            with self.assertRaises(ValueError):
                call()


if __name__ == "__main__":
    unittest.main()
