"""The extended benchmark gives the recorded verdicts again."""
import contextlib
import hashlib
import io
import json
import sys
import tempfile
import unittest
from pathlib import Path

import ultrafastlab

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "validation"
MISSED = {("W01", "sech2, GDD 0, TOD 0, FOD 2e+06, GD 0"), ("W01", "sech2, GDD 600, TOD -20000, FOD 1.5e+06, GD 0")}         # missed by 0.1.1.dev1; its record is kept in validation/history


@unittest.skipUnless((HERE / "extended_results.json").is_file(), "validation folder not present next to the tests")
class Extended(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.stored = json.loads((HERE / "extended_results.json").read_text(encoding="utf-8"))
        sys.path.insert(0, str(ROOT))

    @classmethod
    def tearDownClass(cls):
        sys.path.remove(str(ROOT))

    def test_record(self):
        self.assertEqual(self.stored["limits_sha256"], hashlib.sha256((HERE / "extended_limits.json").read_bytes().replace(b"\r\n", b"\n")).hexdigest())
        self.assertEqual(self.stored["package"], ultrafastlab.__version__)
        self.assertEqual({(r["id"], r["case"]) for r in self.stored["rows"] if not r["passed"]}, set())

    def test_history_is_unchanged(self):
        raw = (HERE / "history" / "extended_results_0.1.1.dev1.json").read_bytes().replace(b"\r\n", b"\n")
        old = json.loads(raw)
        self.assertEqual(old["limits_sha256"], self.stored["limits_sha256"])
        self.assertEqual({(r["id"], r["case"]) for r in old["rows"] if not r["passed"]}, MISSED)
        key = lambda r: (r["id"], r["quantity"], r["case"], r["limit"])
        self.assertEqual([key(r) for r in old["rows"]], [key(r) for r in self.stored["rows"]])

    def test_repeat(self):
        from validation import extended
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()):
            extended.main([str(Path(t) / "r.json")])
            new = json.loads((Path(t) / "r.json").read_text(encoding="utf-8"))
        key = lambda r: (r["id"], r["quantity"], r["case"], r["passed"])
        self.assertEqual([key(r) for r in new["rows"]], [key(r) for r in self.stored["rows"] if r["id"] not in new.get("skipped", [])])


if __name__ == "__main__":
    unittest.main()
