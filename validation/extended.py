"""Extended benchmark: cases that the main benchmark does not contain.   python -m validation.extended [results.json]

References: ``extended_references.py``; limits: ``extended_limits.json``.  Case W02 needs mpmath and is left out without it.
"""
import hashlib
import importlib.util
import json
import math
import platform
import sys
import warnings
from pathlib import Path

import numpy as np

import ultrafastlab as uf

from . import extended_references as ref
from . import references as main_ref

HERE = Path(__file__).resolve().parent
# user-supplied formula with unverified numbers, a test input for the arithmetic; the package has no default sapphire
TEST_CRYSTAL = uf.Material("sapphire o", [float(b) for b, _ in main_ref.SAPPHIRE_O], [float(r) for _, r in main_ref.SAPPHIRE_O], (200, 5000))


def row(quantity, error, case="", **extra):
    return {"quantity": quantity, "case": case, "error": float(error), **extra}


def w01():
    """Fourth-order dispersion and mixed orders, for both pulse shapes."""
    for shape in ("gaussian", "sech2"):
        for gdd, tod, fod, gd in ((900, 0, 0, 0), (0, 0, 2.0e6, 0), (-700, 3.0e4, 0, 0), (600, -2.0e4, 1.5e6, 0), (0, 2.0e4, 0, 60)):
            f = uf.PulseField.from_pulse(uf.Pulse(shape, 40, 900), phase=uf.SpectralPhase(gdd, tod, fod, gd))
            mean, var = ref.delay_and_variance(shape, 40, gdd, tod, fod, gd)
            m, c = f.moments(), f"{shape}, GDD {gdd:g}, TOD {tod:g}, FOD {fod:g}, GD {gd:g}"
            yield row("mean delay (relative to the rms width)", abs(m["mean_fs"] - mean) / math.sqrt(var), c, status=f.status)
            yield row("variance", abs(m["rms_fs"] ** 2 / var - 1), c, status=f.status)
    # the grid of the first run: 16 times the 8192 samples that version 0.1.1.dev1 chose for this pulse
    p, phase = uf.Pulse("sech2", 40, 900), uf.SpectralPhase(0, 0, 2.0e6)
    f = uf.PulseField.from_pulse(p, uf.TimeGrid(16 * 8192, 40 / 24), phase=phase)
    mean, var = ref.delay_and_variance("sech2", 40, 0, 0, 2.0e6)
    yield row("mean delay (relative to the rms width)", abs(f.moments()["mean_fs"] - mean) / math.sqrt(var), "sech2, FOD 2e+06, window 16 times longer", status=f.status)
    yield row("variance", abs(f.moments()["rms_fs"] ** 2 / var - 1), "sech2, FOD 2e+06, window 16 times longer", status=f.status)


def w02():
    p = uf.Pulse("gaussian", 35, 800)
    for gdd, tod in ((0, 6.0e4), (500, 4.0e4), (-900, -3.0e4)):
        f = uf.PulseField.from_pulse(p, phase=uf.SpectralPhase(gdd, tod))
        c = f"GDD {gdd:g}, TOD {tod:g}"
        t, y = f.grid.t, f.power_w / p.peak_power_w
        pick = np.nonzero(y > 1e-6)[0][::7]
        yield row("profile against the Airy function (absolute, input peak = 1)", np.abs(y[pick] - ref.airy_profile(35, gdd, tod, t[pick])).max(), c, points=int(pick.size), status=f.status)


def w03():
    p = uf.Pulse("gaussian", 35, 800)
    phase = uf.SpectralPhase(tod_fs3=6.0e4)
    f = uf.PulseField.from_pulse(p, phase=phase)
    t, w = np.polynomial.legendre.leggauss(1400)
    a, b = -600.0, 1400.0
    t, w = (b - a) / 2 * t + (a + b) / 2, (b - a) / 2 * w
    y = main_ref.pulse_after_phase("gaussian", 35, lambda W: 1.0e4 * W ** 3, t)
    for n in (2, 3):
        yield row("excitation integral after third-order dispersion", abs(f.power_integral(n) / p.peak_power_w ** n / float(w @ y ** n) - 1), f"order {n}", status=f.status)


def w04():
    c = 299.792458
    x, w = np.polynomial.legendre.leggauss(60)
    for name, lo, hi in (("fused silica", 700, 1500), ("calcium fluoride", 700, 1500), ("sapphire o", 700, 1500), ("water", 600, 1000)):
        s = uf.Slab(TEST_CRYSTAL if name == TEST_CRYSTAL.name else name, 10)
        a, b = 2 * math.pi * c / hi, 2 * math.pi * c / lo
        total = sum((b - a) / 2 * v * s.coefficients(2 * math.pi * c / ((b - a) / 2 * u + (a + b) / 2)).gdd_fs2 for u, v in zip(x, w))
        d = s.group_delay_fs(lo) - s.group_delay_fs(hi)
        yield row("difference of group delays against integrated GDD", abs(total / d - 1), f"{name}, {lo} against {hi} nm")


def w05():
    p = uf.Pulse("sech2", 30, 1030)
    one, two = uf.Slab("fused silica", 40), uf.Slab(TEST_CRYSTAL, 15)
    start = uf.PulseField.from_pulse(p, uf.suggest_grid(p, uf.Stack(one, two)))
    top = np.abs(start.envelope).max()
    whole, sliced = start.apply(one), start
    for _ in range(10):
        sliced = sliced.apply(uf.Slab("fused silica", 4))
    yield row("one slab against ten slices (absolute, relative to the peak amplitude)", np.abs(whole.envelope - sliced.envelope).max() / top, "40 mm fused silica")
    yield row("order of two materials (absolute, relative to the peak amplitude)", np.abs(start.apply(one).apply(two).envelope - start.apply(two).apply(one).envelope).max() / top, "fused silica and sapphire")


CASES = {"W01": ("Moments with mixed and fourth-order dispersion", w01), "W02": ("Closed form with the Airy function", w02), "W03": ("Excitation after third-order dispersion", w03),
         "W04": ("Group delay and GDD of materials", w04), "W05": ("Slices and order of elements", w05)}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    raw = (HERE / "extended_limits.json").read_bytes()
    limits, rows, skipped = json.loads(raw), [], []
    warnings.simplefilter("ignore")
    for key, (title, fn) in CASES.items():
        if key == "W02" and not importlib.util.find_spec("mpmath"):
            skipped.append(key)
            print(key, title, "left out: mpmath is not installed")
            continue
        mine = [r | {"id": key, "limit": limits[r["quantity"]], "passed": bool(r["error"] <= limits[r["quantity"]])} for r in fn()]
        rows += mine
        for q in dict.fromkeys(r["quantity"] for r in mine):
            part = [r for r in mine if r["quantity"] == q]
            print(f"{key} {title:48s} {q:72s} {sum(r['passed'] for r in part):2d}/{len(part):<2d} largest {max(r['error'] for r in part):8.1e}  limit {limits[q]:g}")
    bad = [r for r in rows if not r["passed"]]
    print(f"{len(rows) - len(bad)} of {len(rows)} limits met")
    if argv:
        d = {"python": platform.python_version(), "numpy": np.__version__, "package": uf.__version__, "limits_sha256": hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest(), "skipped": skipped, "rows": rows}
        Path(argv[0]).write_text(json.dumps(d, indent=1) + "\n", encoding="utf-8")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
