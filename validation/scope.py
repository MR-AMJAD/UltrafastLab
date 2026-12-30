"""Scope study: signs of high orders against quadrature, grids chosen by hand, and what is known about water.

    python -m validation.scope [results.json]

References: ``scope_references.py``; limits: ``scope_limits.json``.  The other benchmarks keep their cases, limits and records.
"""
import hashlib
import json
import math
import platform
import sys
import warnings
from pathlib import Path

import numpy as np

import ultrafastlab as uf

from . import references as main_ref
from . import scope_references as ref

HERE = Path(__file__).resolve().parent
PULSES = (("sech2", 36, 860), ("sech2", 60, 1040), ("gaussian", 28, 940))
PHASES = tuple((g, s * t, u * f) for g, t, f in ((0, 0, 1.6e6), (0, 1.2e5, 0), (-900, 7.0e4, 9.0e5)) for s in ((1, -1) if t else (1,)) for u in ((1, -1) if f else (1,)))


def row(quantity, case, value, reference, error, **extra):
    return {"quantity": quantity, "case": case, "value": float(value), "reference": float(reference), "error": float(error), **extra}


def delay_of(gdd, tod, fod, fifth=0.0):
    return lambda w: w * (gdd + w * (tod / 2 + w * (fod / 6 + w * fifth / 24)))


def compare(f, mean, var):
    m = f.moments()
    return m, abs(m["mean_fs"] - mean) / math.sqrt(var), abs(m["rms_fs"] ** 2 / var - 1), abs(m["rms_fs"] / math.sqrt(var) - 1)


def p01():
    """Both signs of third and fourth order on the automatic grid, and a phase of fifth order given as samples."""
    for shape, fwhm, nm in PULSES:
        p = uf.Pulse(shape, fwhm, nm)
        for gdd, tod, fod in PHASES:
            f = uf.PulseField.from_pulse(p, phase=uf.SpectralPhase(gdd, tod, fod))
            yield from _three(f, f"{shape}, {fwhm} fs, GDD {gdd:g}, TOD {tod:g}, FOD {fod:g}", *ref.moments(shape, fwhm, delay_of(gdd, tod, fod)))
        for sign in (1, -1):
            g = uf.suggest_grid(p, uf.SpectralPhase(fod_fs4=4e5))
            w = g.offset
            f = uf.PulseField.from_pulse(p, g).apply(sign * (4e5 * w ** 4 / 24 + 2e6 * w ** 5 / 120))
            yield from _three(f, f"{shape}, {fwhm} fs, samples of FOD {sign * 4e5:g} and fifth order {sign * 2e6:g}", *ref.moments(shape, fwhm, delay_of(0, 0, sign * 4e5, sign * 2e6)))


def _three(f, case, mean, var):
    m, a, b, c = compare(f, mean, var)
    say = {"moments": m["status"], "status": f.status, "samples": f.grid.samples}
    yield row("mean delay (relative to the rms width), automatic grid", case, m["mean_fs"], mean, a, **say)
    yield row("variance, automatic grid", case, m["rms_fs"] ** 2, var, b, **say)
    yield row("rms width, automatic grid", case, m["rms_fs"], math.sqrt(var), c, **say)


def p02():
    """The pulse of W01 and its mirror image on the short grid of the first version and on the automatic grid."""
    p = uf.Pulse("sech2", 40, 900)
    for fod in (2.0e6, -2.0e6):
        phase = uf.SpectralPhase(fod_fs4=fod)
        mean, var = ref.moments("sech2", 40, delay_of(0, 0, fod))
        for text, g in (("8192 samples chosen by hand", uf.TimeGrid(8192, 40 / 24)), ("automatic", uf.suggest_grid(p, phase))):
            f = uf.PulseField.from_pulse(p, g, phase)
            m, a, b, c = compare(f, mean, var)
            yield row("variance and mean delay called converged, chosen grid", f"FOD {fod:g}, {text}", m["rms_fs"] ** 2, var, max(a, b), variance_error=b, rms_width_error=c, moments=m["status"], status=f.status, samples=g.samples)


def p03():
    """The complete formula of water, all four terms, against 60-digit differences of the same formula."""
    terms, w = ref.resonances(ref.DAIMON[20.0]), uf.material("water")
    for lam in (450, 520, 633, 780, 800, 900, 1030, 1100):
        got, want = w.beta_derivatives(lam), main_ref.decimal_derivatives(terms, lam)
        for m in range(1, 5):
            yield row("arithmetic of the derivatives, same coefficients", f"water, {lam} nm, order {m}, {w.derivative_status(lam)}", got[m], want[m - 1], abs(got[m] / want[m - 1] - 1))


def p04():
    """No limits: what other published formulas say.  This, not p03, is evidence about the material."""
    w = uf.material("water")
    for lam in (450, 500, 589, 700, 800, 850, 900, 950, 1000, 1030, 1064, 1100):
        v, state = w.beta_derivatives(lam)[2], w.derivative_status(lam)
        yield row("GVD of water against IAPWS R9-97 (absolute, fs2/mm)", f"{lam} nm", v, main_ref.water_gvd(lam), abs(v - main_ref.water_gvd(lam)), derivative_status=state)
        if lam >= 500:
            k = main_ref.wavelength_form_gvd(ref.resonances(ref.KEDENBURG), lam)
            yield row("GVD of water against Kedenburg 2012 (absolute, fs2/mm)", f"{lam} nm", v, k, abs(v - k), derivative_status=state)
        n = ref.index(ref.DAIMON[20.0], lam)
        yield row("index of the 20 C set against the parabola through 19, 21.5 and 24 C (absolute)", f"{lam} nm", n, ref.parabola_at_20(lam), abs(n - ref.parabola_at_20(lam)))


CASES = {"P01": ("Signs of high orders against quadrature", p01), "P02": ("Short and automatic grid", p02), "P03": ("Water, arithmetic only", p03), "P04": ("Water, other formulas", p04)}
CALLED = "variance and mean delay called converged, chosen grid"


def study():
    raw = (HERE / "scope_limits.json").read_bytes().replace(b"\r\n", b"\n")
    limits, rows = json.loads(raw), []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for key, (_, fn) in CASES.items():
            for r in fn():
                limit = limits.get(r["quantity"])
                r |= {"id": key, "limit": limit, "passed": None if limit is None else bool(r["error"] <= limit or (r["quantity"] == CALLED and r["moments"] != "converged"))}
                rows.append(r)
    return {"python": platform.python_version(), "numpy": np.__version__, "package": uf.__version__, "limits_sha256": hashlib.sha256(raw).hexdigest(), "rows": rows}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    d = study()
    for q in dict.fromkeys((r["id"], r["quantity"]) for r in d["rows"]):
        part = [r for r in d["rows"] if (r["id"], r["quantity"]) == q]
        print(f"{q[0]} {q[1]:84s} {sum(r['passed'] is True for r in part):3d}/{len(part):<3d} largest {max(r['error'] for r in part):8.1e}  limit {part[0]['limit']}")
    bad = [r for r in d["rows"] if r["passed"] is False]
    for r in bad:
        print("MISSED", r["id"], r["quantity"], r["case"], f"{r['error']:.3g}", r.get("moments"), r.get("samples"))
    print(f"{sum(r['passed'] is True for r in d['rows'])} of {sum(r['passed'] is not None for r in d['rows'])} limits met")
    if argv:
        Path(argv[0]).write_text(json.dumps(d, indent=1, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
