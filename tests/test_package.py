import contextlib
import io
import json
import re
import tempfile
import unittest
import xml.dom.minidom
from pathlib import Path

import ultrafastlab
from opticalagent_core.runs import InputError, execute, verify_folder
from ultrafastlab import demos
from ultrafastlab.cli import REFERENCE_DIR, main, registry

ROOT = Path(__file__).resolve().parents[1]


class Commands(unittest.TestCase):
    def run_main(self, *args):
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = main(list(args))
        return code, out.getvalue(), err.getvalue()

    def test_engines_and_run(self):
        code, out, _ = self.run_main("engines")
        self.assertEqual(code, 0)
        self.assertEqual(out.count("available"), 3)
        code, out, _ = self.run_main("run", "pulse", "--set", "fwhm_fs=50", "wavelength_nm=1030", "shape=sech2")
        self.assertAlmostEqual(json.loads(out)["time_bandwidth_product"], 0.314833044)

    def test_input_errors(self):
        for args in (("run", "pulse", "--set", "fwhm_fs=50"), ("run", "pulse", "--set", "fwhm_fs=50 mm", "wavelength_nm=800"),
                     ("run", "dispersion", "--set", "fwhm_fs=50", "wavelength_nm=1300", 'materials=[["water", 3]]'), ("run", "nothing")):
            code, out, err = self.run_main(*args)
            self.assertEqual((code, out), (2, ""), args)
            self.assertTrue(err)
        with self.assertRaises(InputError):
            execute(registry(), "dispersion", {"fwhm_fs": 50, "wavelength_nm": 800, "materials": [["BK7", 1]]})

    def test_reference_runs_repeat(self):
        with tempfile.TemporaryDirectory() as d:
            code, out, _ = self.run_main("examples", "--out", d)
            folders = [Path(line) for line in out.split("\n") if line]
            self.assertEqual(len(folders), len(list(REFERENCE_DIR.glob("*.json"))))
            for f in folders:
                self.assertTrue(verify_folder(registry(), f)["ok"])

    @unittest.skipUnless((ROOT / "examples" / "results").is_dir(), "examples not present next to the tests")
    def test_stored_results(self):
        found = list((ROOT / "examples" / "results").glob("*/manifest.json"))
        self.assertEqual(len(found), 3)
        for m in found:
            self.assertTrue(verify_folder(registry(), m.parent)["ok"], m.parent.name)


class Demonstrations(unittest.TestCase):
    def test_files(self):
        with tempfile.TemporaryDirectory() as d:
            for name in ("shapes", "third_order_1300", "excitation"):
                r = demos.write(name, Path(d))
                data = json.loads((Path(d) / name / "result.json").read_text(encoding="utf-8"))
                self.assertIn("simulation", data["kind"])
                for k in r["figures"]:
                    xml.dom.minidom.parse(str(Path(d) / name / f"{k}.svg"))
                for k, t in r["tables"].items():
                    self.assertEqual(len((Path(d) / name / f"{k}.csv").read_text(encoding="utf-8").splitlines()), 1 + len(next(iter(t.values()))))

    def test_third_order_story(self):
        r = demos.third_order_1300()["results"]
        self.assertGreater(r["GDD compensated"]["fwhm_fs"], 28)
        self.assertLess(r["GDD and TOD compensated"]["fwhm_fs"], 22)
        self.assertIn("1129", r["refused request"])

    def test_interactive_page(self):
        with tempfile.TemporaryDirectory() as d:
            text = demos.explorer(Path(d) / "explorer.html").read_text(encoding="utf-8")
        self.assertNotIn("@DATA@", text)
        self.assertNotRegex(text, r"(src|href)\s*=|https?://|fetch\(")
        data = json.loads(re.search(r"const D=(\{.*\});\n", text)[1])
        self.assertEqual([c["name"].split()[0] for c in data["cases"]], ["800", "1030", "1300"])
        for c in data["cases"]:
            self.assertEqual({len(m[k]) for m in c["modes"] for k in ("power", "phase", "fwhm", "p2", "p3", "gdd", "tod")}, {len(c["length"])})
            for m in c["modes"]:
                self.assertAlmostEqual(m["p3"][0], 1, places=3)
                self.assertAlmostEqual(max(m["power"][0]), 1, places=2)


class Metadata(unittest.TestCase):
    @unittest.skipUnless((ROOT / "pyproject.toml").is_file(), "source files not present next to the tests")
    def test_one_version(self):
        for name, pattern in (("pyproject.toml", r'(?m)^version = "(.+?)"'), ("CITATION.cff", r'(?m)^version: "(.+?)"'), ("CHANGELOG.md", r"(?m)^## (\S+)")):
            self.assertEqual(re.search(pattern, (ROOT / name).read_text(encoding="utf-8"))[1], ultrafastlab.__version__, name)


if __name__ == "__main__":
    unittest.main()
