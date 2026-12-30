"""Runs the Python examples of the README and the tutorial and compares their output with the text shown below each of them."""
import contextlib
import importlib.util
import io
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


@unittest.skipUnless((ROOT / "README.md").is_file(), "README.md not present next to the tests")
class Readme(unittest.TestCase):
    def test_examples_print_what_is_shown(self):
        for name, count in (("README.md", 1), ("docs/TUTORIAL.md", 5)):
            pairs = re.findall(r"```python\n(.*?)```\n+```text\n(.*?)```", (ROOT / name).read_text(encoding="utf-8"), re.S)
            self.assertEqual(len(pairs), count)
            for code, shown in pairs:
                if "focal" in code and not importlib.util.find_spec("threephotonsim"):
                    continue
                out = io.StringIO()
                with contextlib.redirect_stdout(out):
                    exec(compile(code, name, "exec"), {"__name__": "readme"})
                self.assertEqual(out.getvalue(), shown)

    def test_second_tutorial(self):
        """One namespace, because each block continues the one before it."""
        pairs, space = re.findall(r"```python\n(.*?)```\n+```text\n(.*?)```", (ROOT / "docs/TUTORIAL_2.md").read_text(encoding="utf-8"), re.S), {"__name__": "tutorial"}
        self.assertEqual(len(pairs), 6)
        for code, shown in pairs:
            out = io.StringIO()
            with contextlib.redirect_stdout(out):
                exec(compile(code, "TUTORIAL_2.md", "exec"), space)
            self.assertEqual(out.getvalue(), shown)

    def test_local_links_and_images_exist(self):
        links = re.findall(r"\]\(([^)]+)\)", (ROOT / "README.md").read_text(encoding="utf-8"))
        local = [t for t in links if not t.startswith("https://")]
        self.assertTrue(local)
        self.assertEqual([t for t in local if not (ROOT / t).is_file()], [])


if __name__ == "__main__":
    unittest.main()
