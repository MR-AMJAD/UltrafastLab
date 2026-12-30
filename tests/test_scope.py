"""Index range and derivative range are kept apart in every output, and the recorded scope study repeats."""
import contextlib
import hashlib
import io
import json
import math
import tempfile
import unittest
from pathlib import Path

import ultrafastlab as uf
from opticalagent_core.runs import execute
from ultrafastlab import demos
from ultrafastlab.cli import registry
from ultrafastlab.materials import RangeError

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "validation"


def level(f, code):
    return next(c.level for c in f.checks if c.code == code)


class Material(unittest.TestCase):
    def test_two_ranges(self):
        d = uf.material("water").data()
        self.assertEqual((d["index_range_nm"], d["derivative_range_nm"]), ([182, 1129], [450, 800]))
        self.assertIn("provisional", d["status"])
        self.assertIsNone(uf.material("fused silica").data()["derivative_range_nm"])
        self.assertEqual({n: uf.material(n).index_relative_to for n in ("fused silica", "calcium fluoride", "water")},
                         {"fused silica": "air", "calcium fluoride": "air", "water": "vacuum"})

    def test_status_of_the_derivatives(self):
        w = uf.material("water")
        self.assertEqual([w.derivative_status(v).split()[0] for v in (449, 450, 800, 801)], ["outside", "inside", "inside", "outside"])
        self.assertIn("outside", w.dispersion(400)["derivative_status"])
        self.assertIn("no separate range", uf.material("fused silica").derivative_status(800))
        with self.assertRaises(RangeError):
            w.derivative_status(1300)
        with self.assertRaises(RangeError):
            w.dispersion(1300)

    def test_energy_outside_the_derivative_range(self):
        far = uf.PulseField.from_pulse(uf.Pulse("gaussian", 100, 780), phase=uf.Slab("water", 1.0))
        near = uf.PulseField.from_pulse(uf.Pulse("gaussian", 30, 795), phase=uf.Slab("water", 1.0))
        self.assertEqual(level(far, "material dispersion spectrum"), "ok")
        self.assertEqual((level(near, "material dispersion data"), level(near, "material dispersion spectrum"), near.status), ("ok", "caution", "caution"))


class Outputs(unittest.TestCase):
    def test_engines(self):
        for name in ("dispersion", "excitation"):
            r = execute(registry(), name, {"fwhm_fs": 100, "wavelength_nm": 1000, "materials": [["water", 1.0], ["fused silica", 2.0]]})
            r = r if isinstance(r, dict) else r.outputs
            data = json.loads(json.dumps(r.get("outputs", r)))["material_data"]
            self.assertEqual([d["material"] for d in data], ["water", "fused silica"])
            self.assertIn("outside", data[0]["derivative_status"])
            self.assertEqual(data[0]["derivative_range_nm"], [450, 800])

    def test_table_and_page(self):
        t = demos.materials()
        self.assertIn("index_relative_to", next(iter(t["tables"].values())))
        self.assertIn("derivative_status", next(iter(t["tables"].values())))
        with tempfile.TemporaryDirectory() as d:
            text = demos.explorer(Path(d) / "e.html").read_text(encoding="utf-8")
        self.assertIn("relative to air; range of the dispersion: no separate range stated", text)


class Study(unittest.TestCase):
    def test_record_and_repeat(self):
        from validation import scope
        stored = json.loads((HERE / "scope_results.json").read_text(encoding="utf-8"))
        self.assertEqual(stored["limits_sha256"], hashlib.sha256((HERE / "scope_limits.json").read_bytes().replace(b"\r\n", b"\n")).hexdigest())
        self.assertEqual(stored["package"], uf.__version__)
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
            scope.main([str(Path(t) / "r.json")])
            new = json.loads((Path(t) / "r.json").read_text(encoding="utf-8"))
        key = lambda r: (r["id"], r["quantity"], r["case"], r["passed"], r.get("moments"))
        self.assertEqual([key(r) for r in new["rows"]], [key(r) for r in stored["rows"]])

    def test_short_grid_is_unresolved_and_automatic_converged(self):
        rows = [r for r in json.loads((HERE / "scope_results.json").read_text(encoding="utf-8"))["rows"] if r["id"] == "P02"]
        self.assertEqual({(r["case"].split(", ")[1], r["moments"]) for r in rows}, {("8192 samples chosen by hand", "unresolved"), ("automatic", "converged")})
        for r in rows:
            if r["moments"] == "unresolved":
                self.assertAlmostEqual(r["variance_error"] / r["rms_width_error"], 2, 3)

    def test_quadrature_against_the_closed_form(self):
        from validation import references, scope_references
        mean, var = scope_references.moments("gaussian", 30, lambda w: -2e4 * w * w / 2)
        a, b, _ = references.gaussian_tod_moments(30, -2e4)
        self.assertLess(max(abs(mean / a - 1), abs(var / b - 1)), 1e-12)
        self.assertTrue(math.isfinite(var))
        self.assertNotIn("import ultrafastlab", (HERE / "scope_references.py").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
