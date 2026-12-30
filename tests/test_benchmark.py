"""The stored benchmark belongs to this version and these limits, and the fast cases still give the same verdicts."""
import contextlib
import hashlib
import importlib.util
import io
import json
import sys
import unittest
from pathlib import Path

import ultrafastlab

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "validation"


@unittest.skipUnless((HERE / "results.json").is_file(), "validation folder not present next to the tests")
class Benchmark(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stored = json.loads((HERE / "results.json").read_text(encoding="utf-8"))
        sys.path.insert(0, str(ROOT))

    @classmethod
    def tearDownClass(cls):
        sys.path.remove(str(ROOT))

    def test_record(self):
        limits = (HERE / "limits.json").read_bytes().replace(b"\r\n", b"\n")
        self.assertEqual(self.stored["limits_sha256"], hashlib.sha256(limits).hexdigest())
        self.assertEqual(self.stored["package_version"], ultrafastlab.__version__)
        text = (ROOT / "docs" / "VALIDATION.md").read_text(encoding="utf-8")
        self.assertIn(f"{self.stored['passed']} rows within the limits, {self.stored['failed']} outside, {self.stored['without_limit']} without a limit", text)

    def test_repeat(self):
        from validation.run import CASES, benchmark
        only = [k for k in CASES if k != "U13" or importlib.util.find_spec("threephotonsim")]
        with contextlib.redirect_stdout(io.StringIO()):
            new = benchmark(only)
        key = lambda r: (r["id"], r["quantity"], r["case"])
        old = {key(r): r["passed"] for r in self.stored["rows"] if r["id"] in only}
        self.assertEqual({key(r): r["passed"] for r in new["rows"]}, old)

    def test_references_do_not_use_the_package(self):
        self.assertNotIn("import ultrafastlab", (HERE / "references.py").read_text(encoding="utf-8").replace("Nothing here imports ultrafastlab", ""))


if __name__ == "__main__":
    unittest.main()
