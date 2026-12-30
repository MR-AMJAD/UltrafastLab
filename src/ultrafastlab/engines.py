"""Typed engines of this package (inputs with units and defaults, plain-data outputs)."""
from __future__ import annotations

import math

from opticalagent_core.registry import EngineSpec, optional, required
from opticalagent_core.runs import InputError

from .dispersion import Slab, SpectralPhase, Stack
from .field import PulseField
from .multiphoton import Excitation, compare
from .pulse import Pulse


def rounded(v):
    """Nine significant digits, so that a repeated run gives the same text although the last bits of an FFT can differ."""
    if isinstance(v, dict):
        return {k: rounded(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [rounded(x) for x in v]
    if isinstance(v, float) and math.isfinite(v):
        return 0.0 if abs(v) < 1e-9 else float(f"{v:.9g}")
    return v


def _guard(fn):
    def run(x: dict) -> dict:
        try:
            return rounded(fn(x))
        except (ValueError, KeyError, TypeError) as e:
            raise InputError(str(e)) from e
    run.__doc__, run.__module__, run.__qualname__ = fn.__doc__, fn.__module__, fn.__qualname__
    return run


def _pulse(x) -> Pulse:
    return Pulse(x["shape"], x["fwhm_fs"], x["wavelength_nm"], x["energy_nj"])


@_guard
def run_pulse(x: dict) -> dict:
    p = _pulse(x)
    return p.summary() | {"repetition_rate_mhz": x["repetition_rate_mhz"], "average_power_mw": p.average_power_mw(x["repetition_rate_mhz"])}


def _through(x):
    p, m = _pulse(x), Stack(*(Slab(name, length) for name, length in x["materials"]))
    c = SpectralPhase(x["compensation_gdd_fs2"], x["compensation_tod_fs3"], label="compensation")
    return p, m, c, PulseField.from_pulse(p, phase=Stack(*m.elements, c))


def _data(m, p) -> list:
    return [s.material.data() | {"derivative_status": s.material.derivative_status(p.wavelength_nm)} for s in m.elements]


@_guard
def run_dispersion(x: dict) -> dict:
    p, m, c, f = _through(x)
    s = f.summary()
    return {"input": p.summary(), "materials": m.coefficients(p.wavelength_nm).as_dict(), "residual": (m.coefficients(p.wavelength_nm) + c).as_dict(),
            "material_data": _data(m, p),
            "output": s | {"skewness": f.moments()["skewness"]}, "width_ratio": s["fwhm_fs"] / p.fwhm_fs, "peak_power_ratio": f.peak_power_w / p.peak_power_w}


@_guard
def run_excitation(x: dict) -> dict:
    p, m, c, f = _through(x)
    a, b = Excitation(p, x["repetition_rate_mhz"]), Excitation(f, x["repetition_rate_mhz"])
    held = ("pulse energy", "average power", "repetition rate")
    return {"fwhm_fs": {"transform limited": p.fwhm_fs, "after the materials": f.fwhm_fs}, "material_data": _data(m, p), "numerical_status": f.status, **{f"order {n}": compare(a, b, n, held) for n in (2, 3)}}


_PULSE = {"fwhm_fs": required("fs"), "wavelength_nm": required("nm"), "shape": optional("", "gaussian"), "energy_nj": optional("nJ", 1.0)}
_PATH = {"materials": required("[name, mm]"), "compensation_gdd_fs2": optional("fs2", 0.0), "compensation_tod_fs3": optional("fs3", 0.0)}
_VALID = ("one direction, no spatial effects", "linear passive materials", "no absorption or reflection loss", "envelope with a carrier inside the material range")

PULSE = EngineSpec("pulse", "Transform-limited pulse: bandwidth, peak power, average power", run_pulse, {**_PULSE, "repetition_rate_mhz": optional("MHz", 80.0)},
                   ("bandwidth", "peak power", "average power"), ("transform-limited pulse",), ("numpy",))
DISPERSION = EngineSpec("dispersion", "Pulse through passive materials and a compensating phase", run_dispersion, {**_PULSE, **_PATH},
                        ("GDD, TOD, FOD", "pulse width", "peak power"), _VALID, ("numpy",), references=("Weiner, Ultrafast Optics (Wiley, 2009)",))
EXCITATION = EngineSpec("excitation", "Relative two- and three-photon excitation after dispersion", run_excitation,
                        {**_PULSE, **_PATH, "repetition_rate_mhz": optional("MHz", 80.0)}, ("relative excitation",),
                        (*_VALID, "excitation proportional to the n-th power of the irradiance", "same focus before and after"), ("numpy",))
ENGINES = (PULSE, DISPERSION, EXCITATION)
