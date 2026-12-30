"""Spatial factor of the excitation: a scalar Gaussian approximation and the vectorial focus of ThreePhotonSim (optional package).

Both give G_n from h(r), the irradiance per unit power in 1/um^2.  Kind 'focus' is h(0)^n, for a point-like object in the focus.  Kind 'volume' is
the integral of h^n over a homogeneous medium.  Neither contains a pulse length, an energy or a power.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass

import numpy as np

from .multiphoton import check_order
from .units import read, wavelength

KINDS = ("focus", "volume")
OLDEST = (0, 9, 1)                      # first ThreePhotonSim whose quadrature follows the distance from the focus


@dataclass(frozen=True)
class SpatialFactor:
    order: int
    value: float
    unit: str
    model: str
    kind: str
    details: dict

    def as_dict(self) -> dict:
        return {"order": self.order, "value": self.value, "unit": self.unit, "model": self.model, "kind": self.kind, **self.details}


def _kind(kind: str, order: int) -> tuple[str, int]:
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {KINDS}")
    n = check_order(order)
    if kind == "volume" and n == 1:
        raise ValueError("one-photon excitation of an unlimited volume is infinite; use order 2 or 3, or kind 'focus'")
    return kind, n


def _unit(kind: str, n: int) -> str:
    return f"um^{(3 if kind == 'volume' else 0) - 2 * n}"


def scalar_gaussian(waist_um, wavelength_nm, order: int, n_medium: float = 1.0, kind: str = "volume") -> SpatialFactor:
    """Paraxial Gaussian focus with the 1/e^2 intensity radius ``waist_um``; closed form for the unlimited volume."""
    kind, n = _kind(kind, order)
    w, lam = 1e3 * read(waist_um if isinstance(waist_um, str) else float(waist_um) * 1e-3, "mm", "waist", positive=True), wavelength(wavelength_nm) * 1e-3
    if not (math.isfinite(n_medium) and n_medium >= 1):
        raise ValueError("n_medium must be at least 1")
    h0 = 2 / (math.pi * w * w)
    half_angle = lam / (math.pi * n_medium * w)
    if half_angle > 0.5:
        raise ValueError("the waist is too small for the paraxial Gaussian beam; use the vectorial model")
    zr = math.pi * w * w * n_medium / lam
    value = h0 ** n
    if kind == "volume":
        value = h0 ** (n - 1) / n * zr * math.sqrt(math.pi) * math.gamma(n - 1.5) / math.gamma(n - 1)
    return SpatialFactor(n, value, _unit(kind, n), "scalar Gaussian", kind, {"waist_um": w, "wavelength_nm": 1e3 * lam, "n_medium": n_medium, "rayleigh_um": zr,
                                                                             "warning": "half angle above 0.2 rad" if half_angle > 0.2 else ""})


def _threephotonsim():
    try:
        import threephotonsim
        from threephotonsim import vectorial
    except ImportError:
        raise ImportError("the vectorial focus needs the package threephotonsim 0.9.1 or newer; the scalar model works without it") from None
    v = tuple(int(x) for x in re.findall(r"\d+", threephotonsim.__version__)[:3])
    if v < OLDEST:
        raise ImportError(f"threephotonsim {threephotonsim.__version__} is too old: 0.9.0 loses accuracy away from the focus; 0.9.1 or newer is needed")
    return vectorial, threephotonsim.__version__


def irradiance_per_power(pupil, x, y, z):
    """h(r) in 1/um^2 from the field of ThreePhotonSim.

    That field is normalised to unit power incident on the pupil plane, with the flux n |E|^2 / 2 for a plane wave.  Power lost at the pupil edge is
    therefore already contained in h.  Near a tight focus n |E|^2 / 2 is the electric energy density in units of a plane wave, the quantity
    that drives the excitation of randomly oriented molecules.
    """
    from threephotonsim.vectorial import field, intensity
    x, y, z = np.broadcast_arrays(x, y, z)
    return 0.5 * pupil.n_medium * intensity(field(pupil, x, y, z)).reshape(x.shape)


def vectorial(NA: float, wavelength_nm, order: int, n_medium: float = 1.333, pupil_fill: float = 1.0, polarization: str = "x", kind: str = "volume",
              phase=None, half_depth_um: float | None = None, nodes: tuple = (24, 18, 12)) -> SpatialFactor:
    """Spatial factor of an ideal aplanatic objective, calculated with ThreePhotonSim at one wavelength.

    'volume' integrates within a cone-like region that follows the beam, to 20 axial scale lengths or ``half_depth_um`` on both sides, and reports the
    change with 1.4 times as many nodes and the change from a region of half the depth.  ``nodes`` are the radial, axial (per side) and
    azimuthal numbers.  Without aberration the symmetry of the focus is used, so only a part of these points is calculated.
    """
    kind, n = _kind(kind, order)
    lam = wavelength(wavelength_nm)
    tps, version = _threephotonsim()
    p = tps.Pupil(NA, n_medium, lam, pupil_fill, polarization, phase, nr=24, nphi=24, tolerance=1e-9)
    info = {"NA": NA, "n_medium": n_medium, "wavelength_nm": lam, "pupil_fill": pupil_fill, "polarization": polarization, "threephotonsim": version}
    peak = float(irradiance_per_power(p, 0.0, 0.0, 0.0).ravel()[0])
    info["irradiance_per_power_at_focus_per_um2"] = peak
    if kind == "focus":
        return SpatialFactor(n, peak ** n, _unit(kind, n), "vectorial", kind, info)
    e = 1.0 if pupil_fill <= 0 else pupil_fill / math.hypot(1, pupil_fill)
    a, z0 = lam * 1e-3 / (math.pi * NA * e), n_medium * lam * 1e-3 / (math.pi * (NA * e) ** 2)
    depth = 20 * z0 if half_depth_um is None else read(half_depth_um * 1e-3, "mm", "half_depth", positive=True) * 1e3

    def integral(depth, scale=1.0):
        ns, nu, nf = (math.ceil(scale * k) for k in nodes)
        nf = 4 * math.ceil(nf / 4)
        s, ws = np.polynomial.legendre.leggauss(ns)
        s, ws = 2.0 * (s + 1), 2.0 * ws                                      # 0 ... 4 beam radii
        u, wu = np.polynomial.legendre.leggauss(nu)
        um = math.atan(depth / z0)
        u, wu = (u + 1) / 2, wu / 2                                          # one side of the focal plane
        z, wz = z0 * np.tan(um * u), um * wu * z0 / np.cos(um * u) ** 2
        if phase is None:                                                    # mirror symmetric; round except for linear polarisation
            wz, nq = 2 * wz, nf // 4 if polarization in ("x", "y") else 1
        else:
            z, wz, nq = np.concatenate([z, -z]), np.concatenate([wz, wz]), nf
        f = 2 * math.pi * (np.arange(nq) + 0.5) / nf
        w = a * np.sqrt(1 + (z / z0) ** 2)
        total = 0.0
        for zk, wk, rk in zip(z, wz, w):                                     # one plane at a time: far planes need more pupil nodes
            r = s * rk
            h = irradiance_per_power(p, r[:, None] * np.cos(f), r[:, None] * np.sin(f), zk)
            total += wk * float((ws * rk * r * (h ** n).sum(1)).sum()) * 2 * math.pi / nq
        return total
    value = integral(depth)
    info |= {"half_depth_um": depth, "radius_in_beam_radii": 4.0, "change_with_more_nodes": float(abs(integral(depth, 1.4) / value - 1)),
             "part_beyond_half_the_depth": float(1 - integral(depth / 2) / value)}
    return SpatialFactor(n, float(value), _unit(kind, n), "vectorial", kind, info)


def wavelength_spread(factor_of, wavelength_nm, bandwidth_nm) -> float:
    """Largest relative change of a spatial factor between the centre and the two half-maximum wavelengths of the spectrum.

    ``factor_of(wavelength_nm)`` returns a ``SpatialFactor``.  The factorisation into time and space assumes that this number is small.
    """
    lam, d = wavelength(wavelength_nm), read(bandwidth_nm, "nm", "bandwidth", positive=True)
    c = factor_of(lam).value
    return max(abs(factor_of(lam + s * d / 2).value / c - 1) for s in (-1, 1))
