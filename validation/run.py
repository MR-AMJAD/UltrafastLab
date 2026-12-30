"""Run the benchmark:  python -m validation.run [results.json] [--csv FILE]

Every row is kept, also failed ones.  Exit status 1 if a limit is exceeded.
"""
import argparse
import csv
import hashlib
import json
import platform
import sys
import time
import warnings
from pathlib import Path

import numpy

import ultrafastlab

from .cases import CASES

HERE = Path(__file__).resolve().parent


def judge(row, limits):
    if row.get("no_limit"):
        return None, None
    q = row["quantity"]
    if row.get("exact"):
        return 0.0, row["error"] == 0
    if q == "bad setting":
        return None, row["status"] == "unreliable"
    if row.get("at_least"):
        return limits[q], row["error"] >= limits[q]
    return limits[q], bool(row["error"] <= limits[q]) and row.get("status") != "unreliable"


def benchmark(only=None):
    text = (HERE / "limits.json").read_bytes().replace(b"\r\n", b"\n")
    limits, rows = json.loads(text), []
    for key, (title, fn) in CASES.items():
        if only and key not in only:
            continue
        t = time.perf_counter()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            got = list(fn())
        for r in got:
            r["limit"], r["passed"] = judge(r, limits[key])
            rows.append({"id": key, "title": title, **r})
        print(f"{key} {title}: {sum(r['passed'] is True for r in got)} passed, {sum(r['passed'] is False for r in got)} failed, "
              f"{sum(r['passed'] is None for r in got)} without limit, {time.perf_counter() - t:.1f} s", flush=True)
    return {"package_version": ultrafastlab.__version__, "limits_sha256": hashlib.sha256(text).hexdigest(), "python": platform.python_version(),
            "numpy": numpy.__version__, "passed": sum(r["passed"] is True for r in rows), "failed": sum(r["passed"] is False for r in rows),
            "without_limit": sum(r["passed"] is None for r in rows), "rows": rows}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="python -m validation.run")
    ap.add_argument("out", nargs="?", type=Path)
    ap.add_argument("--csv", type=Path)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    res = benchmark(a.only)
    if a.out:
        a.out.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8", newline="\n")
    if a.csv:
        keys = ["id", "title", "quantity", "case", "value", "reference", "error", "limit", "passed", "status"]
        with a.csv.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, keys, extrasaction="ignore", lineterminator="\n")
            w.writeheader()
            w.writerows(res["rows"])
    for r in res["rows"]:
        if r["passed"] is False:
            print("FAILED", r["id"], r["quantity"], r["case"], f"error {r['error']:.3g}, limit {r['limit']}, status {r.get('status')}")
    print(f"{res['passed']} passed, {res['failed']} failed, {res['without_limit']} without limit")
    return 1 if res["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
