"""Benchmark cases.  Each function yields rows: quantity, case, value, reference, error and, where a pulse was sampled, its numerical status."""
import math
import warnings

import numpy as np

import ultrafastlab as ul
from ultrafastlab import focal
from ultrafastlab.pulse import PEAK_FACTOR, TIME_BANDWIDTH, shape_factor
from ultrafastlab.units import UnitError

from . import references as ref

WAVES = (800, 1030, 1300)
# user-supplied formula with unverified numbers, a test input for the arithmetic; the package has no default sapphire
TEST_CRYSTAL = ul.Material("sapphire o", [float(b) for b, _ in ref.SAPPHIRE_O], [float(r) for _, r in ref.SAPPHIRE_O], (200, 5000))


def rel(q, case, value, reference, **k):
    return {"quantity": q, "case": case, "value": float(value), "reference": float(reference), "error": abs(value / reference - 1), **k}


def absolute(q, case, value, reference=0.0, **k):
    e = float(np.max(np.abs(np.asarray(value) - np.asarray(reference))))
    return {"quantity": q, "case": case, "value": None, "reference": None, "error": e, **k}


def _shape(shape):
    yield rel("time-bandwidth product", "closed form against direct Fourier integral", TIME_BANDWIDTH[shape], ref.time_bandwidth(shape))
    yield rel("peak power factor", "closed form against quadrature", PEAK_FACTOR[shape], 1 / ref.integral(lambda t: ref.power(shape, 1.0, t), -40, 40).real)
    for lam, t in ((800, 30), (1030, 150), (1300, 60)):
        f = ul.PulseField.from_pulse(ul.Pulse(shape, t, lam))
        yield rel("sampled time-bandwidth product", f"{t} fs at {lam} nm", f.fwhm_fs * f.bandwidth_thz * 1e-3, TIME_BANDWIDTH[shape], status=f.status)


def u03():
    for lam, t, d in ((800, 20, 300), (800, 30, -1000), (1030, 100, 5000), (1030, 100, 40000), (1300, 50, 2500)):
        f = ul.PulseField.from_pulse(ul.Pulse("gaussian", t, lam), phase=ul.SpectralPhase(d))
        exact = t * math.sqrt(1 + (4 * math.log(2) * d / t ** 2) ** 2)
        case = f"{t} fs at {lam} nm, GDD {d} fs2"
        yield rel("width", case, f.fwhm_fs, exact, status=f.status)
        s = np.linspace(-1.2, 1.2, 9) * exact
        i = np.abs(f.grid.t[:, None] - s).argmin(0)
        yield absolute("power profile (absolute, input peak = 1)", case, f.power_w[i] / ul.Pulse("gaussian", t, lam).peak_power_w,
                       ref.pulse_after_phase("gaussian", t, lambda w: d * w * w / 2, f.grid.t[i]), status=f.status)
        x, nu = f.instantaneous_frequency(0.1)
        slope = np.polyfit(x[1:-1], nu[1:-1], 1)[0] * 2 * math.pi * 1e-3
        s2 = t ** 2 / (4 * math.log(2))
        yield rel("chirp rate", case, slope, d / (s2 ** 2 + d ** 2), status=f.status)


def u04():
    for shape in ul.pulse.SHAPES:
        p, g = ul.Pulse(shape, 40, 800), ul.TimeGrid(4096, 1.5)
        a, b = (ul.PulseField.from_pulse(p, g).apply(ul.SpectralPhase(s * 1500)) for s in (1, -1))
        yield absolute("power profile, opposite sign (absolute)", f"{shape}, 40 fs, GDD +-1500 fs2", a.power_w / p.peak_power_w, b.power_w / p.peak_power_w, status=a.status)


def u05():
    path = ul.Stack(ul.Slab("fused silica", 30), ul.Slab(TEST_CRYSTAL, 5))
    for shape in ul.pulse.SHAPES:
        for lam in WAVES:
            p = ul.Pulse(shape, 50, lam)
            f0 = ul.PulseField.from_pulse(p, ul.suggest_grid(p, path))
            back = f0.apply(path).apply(-path.phase_at(f0.grid.offset, lam))
            yield absolute("envelope after equal and opposite phase (absolute)", f"{shape}, 50 fs at {lam} nm, {path.label}",
                           back.envelope / math.sqrt(p.peak_power_w), f0.envelope / math.sqrt(p.peak_power_w), status=back.status)


def u06():
    for shape in ul.pulse.SHAPES:
        for lam in WAVES:
            f = ul.PulseField.from_pulse(ul.Pulse(shape, 35, lam, 3.0), phase=ul.SpectralPhase(800, 4000))
            case = f"{shape}, 35 fs at {lam} nm"
            yield rel("energy in time against spectrum", case, f.energy_nj, f.spectral_energy_nj, status=f.status)
            x, s = f.spectral_density("nm", 1e-9)
            yield rel("energy on the wavelength axis", case, np.sum((s[1:] + s[:-1]) / 2 * np.diff(x)), 3.0, status=f.status)


def u07():
    for lam in WAVES:
        p = ul.Pulse("sech2", 45, lam, 2.0)
        path = ul.Stack(ul.Slab("fused silica", 40), ul.SpectralPhase(-600, 9000, -50000))
        f0 = ul.PulseField.from_pulse(p, ul.suggest_grid(p, path))
        f = f0.apply(path)
        yield rel("energy change", f"45 fs at {lam} nm, {path.label}", f.energy_nj, f0.energy_nj, status=f.status)
        yield absolute("spectrum change", f"45 fs at {lam} nm", np.abs(f.spectrum) / np.abs(f0.spectrum).max(), np.abs(f0.spectrum) / np.abs(f0.spectrum).max(), status=f.status)


def u08():
    for t, d in ((30, 5000), (30, -5000), (30, 60000), (50, 20000)):
        p = ul.Pulse("gaussian", t, 800)
        f, case = ul.PulseField.from_pulse(p, phase=ul.SpectralPhase(0, d)), f"{t} fs, TOD {d} fs3"
        m, v, k = ref.gaussian_tod_moments(t, d)
        got = f.moments()
        yield rel("mean delay", case, got["mean_fs"], m, status=f.status)
        yield rel("variance", case, got["rms_fs"] ** 2, v, status=f.status)
        yield rel("third central moment", case, got["skewness"] * got["rms_fs"] ** 3, k, status=f.status)
        i = np.abs(f.grid.t[:, None] - np.sign(d) * np.linspace(-1.5, 6, 11) * t).argmin(0)
        yield absolute("power profile (absolute, input peak = 1)", case, f.power_w[i] / p.peak_power_w,
                       ref.pulse_after_phase("gaussian", t, lambda w: d * w ** 3 / 6, f.grid.t[i]), status=f.status)
    p, g = ul.Pulse("sech2", 40, 1030), ul.TimeGrid(8192, 1.0)
    a, b = (ul.PulseField.from_pulse(p, g).apply(ul.SpectralPhase(0, s * 30000)) for s in (1, -1))
    yield absolute("mirror image for opposite TOD (absolute)", "sech2, 40 fs, TOD +-30000 fs3", a.power_w[1:] / p.peak_power_w, b.power_w[1:][::-1] / p.peak_power_w, status=a.status)


def u09():
    p, d = ul.Pulse("gaussian", 40, 800), 700.0
    exact, errors = 40 * math.sqrt(1 + (4 * math.log(2) * d / 1600) ** 2), {}
    for n in (4, 8, 16, 32, 64):
        f = ul.PulseField.from_pulse(p, ul.TimeGrid(256 * n // 4, 40 / n), ul.SpectralPhase(d))
        errors[n] = abs(f.fwhm_fs / exact - 1)
        yield rel("width", f"{n} samples per input FWHM", f.fwhm_fs, exact, status=f.status, no_limit=True)
        if n == 8:
            i = np.abs(f.grid.t[:, None] - np.linspace(-1, 1, 7) * exact).argmin(0)
            yield absolute("power profile at 8 samples per FWHM (absolute)", "GDD 700 fs2", f.power_w[i] / p.peak_power_w,
                           ref.pulse_after_phase("gaussian", 40, lambda w: d * w * w / 2, f.grid.t[i]), status=f.status)
    yield {"quantity": "width at the finest grid", "case": "64 samples per input FWHM", "value": errors[64], "reference": 0.0, "error": errors[64]}
    order = math.log(errors[8] / errors[64]) / math.log(8)
    yield {"quantity": "observed order of the width", "case": "8 to 64 samples", "value": order, "reference": 4.0, "error": order, "at_least": True}


def u10():
    known = lambda name: TEST_CRYSTAL if name == TEST_CRYSTAL.name else ul.material(name)
    for name, terms in (("fused silica", ref.SILICA), ("calcium fluoride", ref.CAF2), ("sapphire o", ref.SAPPHIRE_O)):
        for lam in WAVES:
            got, want = known(name).beta_derivatives(lam), ref.decimal_derivatives(terms, lam)
            for m in range(1, 5):
                yield rel("derivatives against 60-digit differences", f"{name}, {lam} nm, order {m}", got[m], want[m - 1])
            yield rel("GVD in wavelength form", f"{name}, {lam} nm", got[2], ref.wavelength_form_gvd(terms, lam))
        for lam, pair in ref.TABLE[name].items():
            got = known(name).beta_derivatives(lam)
            for q, v, published in (("GDD", got[2], pair[0]), ("TOD", got[3], pair[1])):
                yield {"quantity": f"published {q} table (units of the last digit)", "case": f"{name}, {lam} nm", "value": v, "reference": float(published),
                       "error": abs(v - published) / ref.UNIT(published)}
    yield rel("published GVD at 800 nm", "fused silica, 362 fs2/cm in arXiv:1405.4171", ul.material("fused silica").beta_derivatives(800)[2], 36.2)
    for lam, want in ((589.0, 1.334344), (1013.98, 1.326135)):
        yield absolute("IAPWS check values (absolute)", f"{lam} nm, 0 C, 0.1 MPa", ref.water_index(lam, 0.0, 999.843), want)
    w = ul.material("water")
    for lam in (400, 589, 800, 1030, 1100):
        a, b = w.index(lam), ref.water_index(lam)
        yield {"quantity": "water index (absolute)", "case": f"{lam} nm, 20 C, against IAPWS R9-97", "value": a, "reference": b, "error": abs(a - b)}
    yield rel("water GVD at 800 nm", "against IAPWS R9-97", w.beta_derivatives(800)[2], ref.water_gvd(800))
    yield {"quantity": "water GVD near the end of the range", "case": "1030 nm, against IAPWS R9-97", "value": w.beta_derivatives(1030)[2], "reference": ref.water_gvd(1030),
           "error": abs(w.beta_derivatives(1030)[2] - ref.water_gvd(1030)), "no_limit": True}
    from decimal import Decimal as D
    for name, terms, lam in (("fused silica", ref.SILICA, 800), ("fused silica", ref.SILICA, 1300)):
        off = np.array([-0.3, -0.1, 0.05, 0.2])
        pi = D("3.14159265358979323846264338327950288419716939937510582097494459")
        w0, b = 2 * pi * D("299.792458") / D(lam), ref.decimal_derivatives(terms, lam)
        want = [float(10 * (ref.decimal_beta(terms, w0 + D(repr(float(x)))) - ref.decimal_beta(terms, w0))) - 10 * b[0] * float(x) for x in off]
        yield absolute("full index phase (absolute, rad)", f"10 mm {name}, {lam} nm", ul.Slab(name, 10).phase_at(off, lam), want)


def u11():
    for shape in ul.pulse.SHAPES:
        area = ref.integral(lambda t: ref.power(shape, 1.0, t), -40, 40).real
        f = ul.PulseField.from_pulse(ul.Pulse(shape, 70, 1030))
        for n in (2, 3):
            want = ref.integral(lambda t: ref.power(shape, 1.0, t) ** n, -40, 40).real / area ** n
            yield rel("shape factor", f"{shape}, order {n}", shape_factor(shape, n), want)
            yield rel("sampled shape factor", f"{shape}, order {n}", ul.concentration(f, n) * 70 ** (n - 1), want, status=f.status)
    held = ("pulse energy", "average power", "repetition rate")
    for t, d, lam in ((50, 1500, 1300), (30, -800, 800), (100, 20000, 1030)):
        p = ul.Pulse("gaussian", t, lam)
        f = ul.PulseField.from_pulse(p, phase=ul.SpectralPhase(d))
        for n in (2, 3):
            got = ul.compare(ul.Excitation(p, 10), ul.Excitation(f, 10), n, held)["relative_excitation"]
            yield rel("excitation after GDD", f"{t} fs, {d} fs2, order {n}", got, (1 + (4 * math.log(2) * d / t ** 2) ** 2) ** (-(n - 1) / 2), status=f.status)
    p = ul.Pulse("sech2", 80, 1300)
    for n in (2, 3):
        a, b = (ul.Excitation(p.with_average_power(100, r), r) for r in (80, 5))
        yield rel("scaling with rate at fixed average power", f"80 to 5 MHz, order {n}", ul.compare(a, b, n, "average power")["relative_excitation"], 16.0 ** (n - 1))
        c = ul.PulseField.from_pulse(ul.Pulse("gaussian", 60, 1300, 2.0), phase=ul.SpectralPhase(1200))
        got = ul.concentration(c, n) * (2e6) ** n * focal.scalar_gaussian(3.0, 1300, n).value
        yield rel("factor product against direct integration", f"60 fs, 1200 fs2, waist 3 um, order {n}", got, ref.four_dimensional("gaussian", 60, 2e6, 3.0, 1.3, n, 1200), status=c.status)


def u12():
    def grid_small():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return ul.PulseField.from_pulse(ul.Pulse("gaussian", 30, 800), ul.TimeGrid(64, 2.0), ul.SpectralPhase(5000), strict=True)
    p, q = ul.Pulse("gaussian", 50, 800), ul.Pulse("gaussian", 50, 800, 2.0)
    cases = [("width in mm", UnitError, lambda: ul.Pulse("gaussian", "50 mm", 800)), ("wavelength in fs", UnitError, lambda: ul.Pulse("gaussian", 50, "800 fs")),
             ("text without unit", UnitError, lambda: ul.Pulse("gaussian", "50", 800)), ("unknown unit", UnitError, lambda: ul.Pulse("gaussian", "50 furlong", 800)),
             ("GDD in fs3", UnitError, lambda: ul.SpectralPhase("100 fs3")), ("length in fs2", UnitError, lambda: ul.Slab("fused silica", "3 fs2")),
             ("negative width", ValueError, lambda: ul.Pulse("gaussian", -50, 800)), ("zero energy", ValueError, lambda: ul.Pulse("gaussian", 50, 800, 0)),
             ("not a number", ValueError, lambda: ul.Pulse("gaussian", math.nan, 800)), ("infinite wavelength", ValueError, lambda: ul.Pulse("gaussian", 50, math.inf)),
             ("true as a number", ValueError, lambda: ul.Pulse("gaussian", True, 800)), ("unknown shape", ValueError, lambda: ul.Pulse("square", 50, 800)),
             ("bandwidth beyond zero frequency", ValueError, lambda: ul.bandwidth_nm(800, 800)), ("pulse shorter than half a cycle", ValueError, lambda: ul.Pulse("gaussian", 0.5, 800)),
             ("negative length", ValueError, lambda: ul.Slab("fused silica", -1)), ("water at 1300 nm", ul.RangeError, lambda: ul.material("water").dispersion(1300)),
             ("spectrum beyond the range", ul.RangeError, lambda: ul.PulseField.from_pulse(ul.Pulse("gaussian", 15, 1100), phase=ul.Slab("water", 1))),
             ("pending material", ul.PendingDataError, lambda: ul.Slab("BK7", 1)), ("pulse larger than its window, strict", ul.SamplingError, grid_small),
             ("comparison under a false condition", ValueError, lambda: ul.compare(ul.Excitation(p, 1), ul.Excitation(q, 1), 3, "pulse energy")),
             ("bare number as spatial factor", TypeError, lambda: ul.compare(ul.Excitation(p, 1), ul.Excitation(p, 1), 3, "pulse energy", (1.0, 2.0))),
             ("scalar against vectorial", ValueError, lambda: ul.compare(ul.Excitation(p, 1), ul.Excitation(p, 1), 3, "pulse energy", (focal.scalar_gaussian(1, 800, 3), focal.SpatialFactor(3, 1.0, "", "vectorial", "volume", {})))),
             ("overlapping pulses", ValueError, lambda: ul.Excitation(ul.Pulse("gaussian", "5 ns", 800), 80))]
    for name, kind, call in cases:
        try:
            call()
            got = "nothing"
        except Exception as e:                                              # the type is what is tested
            got = type(e).__name__ if type(e) is not kind else kind.__name__
        yield {"quantity": "rejected with", "case": name, "value": got, "reference": kind.__name__, "error": float(got != kind.__name__), "exact": True}


def u13():
    for n in (2, 3):
        for w in (2.0, 5.0):
            want = ref.four_dimensional("gaussian", 100, 1e6, w, 1.03, n) / (1e6 ** n * shape_factor("gaussian", n) / 100 ** (n - 1))
            yield rel("scalar volume factor", f"waist {w:g} um at 1030 nm, order {n}", focal.scalar_gaussian(w, 1030, n).value, want)
    waist = 1.3 / (math.pi * 0.1 * 0.3)
    v = focal.vectorial(0.1, 1300, 3, 1.0, 0.3)
    yield rel("vectorial against scalar at low NA", "volume, order 3, NA 0.1, fill 0.3", v.value, focal.scalar_gaussian(waist, 1300, 3).value)
    for n in (2, 3):
        yield rel("vectorial against scalar at low NA", f"focus, order {n}, NA 0.1, fill 0.3", focal.vectorial(0.1, 1300, n, 1.0, 0.3, kind="focus").value,
                  focal.scalar_gaussian(waist, 1300, n, kind="focus").value)
    from threephotonsim.vectorial import Pupil
    r, wr = np.polynomial.legendre.leggauss(60)
    r, wr = 2 * waist * (r + 1), 2 * waist * wr
    h = np.mean([focal.irradiance_per_power(Pupil(0.1, 1.0, 1300, 0.3), r * math.cos(a), r * math.sin(a), 0.0) for a in (math.pi / 4, 3 * math.pi / 4)], axis=0)
    yield rel("unit power through the focal plane", "NA 0.1, fill 0.3", float(np.sum(2 * math.pi * r * wr * h)), 1.0)
    for lam in WAVES:
        t = focal.vectorial(0.8, lam, 3, 1.333, 1.0)
        yield {"quantity": "node convergence of the vectorial volume", "case": f"NA 0.8, {lam} nm, order 3", "value": t.value, "reference": None,
               "error": t.details["change_with_more_nodes"], "no_limit": True}


def u14():
    p, d = ul.Pulse("gaussian", 30, 800), 4000.0
    exact = 30 * math.sqrt(1 + (4 * math.log(2) * d / 900) ** 2)
    grids = (("window too short, the pulse wraps around", ul.TimeGrid(128, 1.5), ul.TimeGrid(2048, 1.5)), ("time step too large, the spectrum is cut", ul.TimeGrid(512, 40.0), ul.TimeGrid(4096, 2.5)))
    for name, bad, good in grids:
        for label, g in (("bad setting", bad), ("corrected setting", good)):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                f = ul.PulseField.from_pulse(p, g, ul.SpectralPhase(d))
            yield rel(label, name, f.fwhm_fs, exact, status=f.status)


CASES = {"U01": ("Gaussian time-bandwidth product", lambda: _shape("gaussian")), "U02": ("Sech-squared time-bandwidth product", lambda: _shape("sech2")),
         "U03": ("Gaussian broadening under pure GDD", u03), "U04": ("Symmetry of positive and negative GDD", u04), "U05": ("Recovery with the opposite phase", u05),
         "U06": ("Parseval and spectral axes", u06), "U07": ("Energy under pure phase", u07), "U08": ("Third-order asymmetry", u08), "U09": ("Convergence", u09),
         "U10": ("Material dispersion", u10), "U11": ("Relative excitation", u11), "U12": ("Rejection of invalid input", u12), "U13": ("Spatial factors and ThreePhotonSim", u13),
         "U14": ("Deliberately bad grids", u14)}
