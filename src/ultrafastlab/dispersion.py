"""Spectral phase of passive elements, pulse broadening and compensation.

phi(W) = phi0 + GD W + GDD W^2 / 2 + TOD W^3 / 6 + FOD W^4 / 24, W = w - w0 in rad/fs.  Normal dispersion has GDD > 0: low frequencies come first.
Pulses are described in the frame that moves with the group delay at the carrier, so phi0 and GD of a material are reported but not applied.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np

from .checks import grade
from .materials import Material, RangeError, UserMaterial, material as find
from .pulse import LN2
from .units import omega, read, wavelength


@dataclass(frozen=True)
class SpectralPhase:
    """Polynomial phase; numbers in fs, fs^2, fs^3 and fs^4."""
    gdd_fs2: float = 0.0
    tod_fs3: float = 0.0
    fod_fs4: float = 0.0
    gd_fs: float = 0.0
    phase_rad: float = 0.0
    label: str = "polynomial phase"

    def __post_init__(self):
        for k, unit in (("gdd_fs2", "fs2"), ("tod_fs3", "fs3"), ("fod_fs4", "fs4"), ("gd_fs", "fs")):
            object.__setattr__(self, k, read(getattr(self, k), unit, k))
        if not math.isfinite(self.phase_rad):
            raise ValueError("phase_rad must be finite")

    def phase_at(self, offset, wavelength_nm=None):
        w = np.asarray(offset, float)
        return self.phase_rad + w * (self.gd_fs + w * (self.gdd_fs2 / 2 + w * (self.tod_fs3 / 6 + w * self.fod_fs4 / 24)))

    def group_delay(self, offset):
        """Delay in fs of the spectral component at this offset."""
        w = np.asarray(offset, float)
        return self.gd_fs + w * (self.gdd_fs2 + w * (self.tod_fs3 / 2 + w * self.fod_fs4 / 6))

    def group_delay_at(self, offset, wavelength_nm=None):
        return self.group_delay(offset)

    def coefficients(self, wavelength_nm=None) -> "SpectralPhase":
        return self

    def __neg__(self) -> "SpectralPhase":
        return SpectralPhase(-self.gdd_fs2, -self.tod_fs3, -self.fod_fs4, -self.gd_fs, -self.phase_rad, f"inverse of {self.label}")

    def __add__(self, other: "SpectralPhase") -> "SpectralPhase":
        if not isinstance(other, SpectralPhase):
            return NotImplemented
        return SpectralPhase(self.gdd_fs2 + other.gdd_fs2, self.tod_fs3 + other.tod_fs3, self.fod_fs4 + other.fod_fs4, self.gd_fs + other.gd_fs,
                             self.phase_rad + other.phase_rad, f"{self.label} + {other.label}")

    def as_dict(self) -> dict:
        return {"gdd_fs2": self.gdd_fs2, "tod_fs3": self.tod_fs3, "fod_fs4": self.fod_fs4}


@dataclass(frozen=True)
class Slab:
    """Plane-parallel piece of a material, passed once at normal incidence.  A plain length is in mm.

    With ``order=None`` the full index formula is used for the phase; ``order`` 2, 3 or 4 cuts the Taylor series there.
    """
    material: Material | UserMaterial | str
    length_mm: float
    order: int | None = None

    def __post_init__(self):
        if isinstance(self.material, str):
            object.__setattr__(self, "material", find(self.material))
        object.__setattr__(self, "length_mm", read(self.length_mm, "mm", "length", not_negative=True))
        if self.order not in (None, 2, 3, 4):
            raise ValueError("order must be None, 2, 3 or 4")

    @property
    def label(self) -> str:
        return f"{self.length_mm:g} mm {self.material.name}"

    def coefficients(self, wavelength_nm) -> SpectralPhase:
        """GDD, TOD and FOD at this wavelength.  Group delay and absolute phase are left out (moving frame)."""
        b = self.material.beta_derivatives(wavelength_nm)
        L = self.length_mm
        return SpectralPhase(b[2] * L, b[3] * L if self.order != 2 else 0.0, b[4] * L if self.order in (None, 4) else 0.0, label=self.label)

    def group_delay_fs(self, wavelength_nm) -> float:
        """Transit time of the pulse centre; NaN for user coefficients."""
        return self.material.beta_derivatives(wavelength_nm, 1)[1] * self.length_mm

    def clip(self, wavelength_nm) -> tuple[float, float]:
        """Lowest and highest frequency offset for which the material data are valid."""
        w0, (lo, hi) = omega(wavelength(wavelength_nm)), self.material.valid_nm
        return omega(hi) - w0, omega(lo) - w0

    def outside(self, offset, weight, wavelength_nm):
        """Checks of the material data.  Share of the spectral energy outside the valid range: more than one part in a million is refused."""
        a, b = self.clip(wavelength_nm)
        w = np.asarray(offset, float)
        share = float(weight[(w < a) | (w > b)].sum() / weight.sum())
        if share > 1e-6:
            lo, hi = self.material.valid_nm
            raise RangeError(f"{self.material.name}: {100 * share:.2g} % of the spectrum lies outside the valid range {lo:g} to {hi:g} nm")
        checks = (grade("outside material range", share, 1e-9, 1e-6, "share of the energy without valid index data; it keeps the phase of the nearest valid frequency"),)
        good = getattr(self.material, "dispersion_nm", None)
        if good and self.length_mm:
            past = max(good[0] / float(wavelength_nm), float(wavelength_nm) / good[1])
            checks += (grade("material dispersion data", past, 1.0, math.inf, f"{self.material.name}: GVD is supported by a second formula only from {good[0]:g} to {good[1]:g} nm; "
                             "the value is the carrier's distance from that range as a ratio"),)
            w0 = omega(wavelength(wavelength_nm))
            part = float(weight[(w < omega(good[1]) - w0) | (w > omega(good[0]) - w0)].sum() / weight.sum())
            checks += (grade("material dispersion spectrum", part, 0.01, math.inf, f"{self.material.name}: share of the energy at wavelengths outside {good[0]:g} to {good[1]:g} nm, "
                             "where the index is valid but its derivatives are not supported"),)
        return checks

    def group_delay_at(self, offset, wavelength_nm):
        """Slope of ``phase_at`` in fs, relative to the carrier.  Beyond the valid range the phase is constant and the slope zero."""
        if self.order is not None or isinstance(self.material, UserMaterial):
            return self.coefficients(wavelength_nm).group_delay(offset)
        w0, (a, b), w = omega(wavelength(wavelength_nm)), self.clip(wavelength_nm), np.asarray(offset, float)
        inside = (w > a) & (w < b)
        out = np.zeros(w.shape)
        out[inside] = self.length_mm * (self.material.group_delay_per_mm(w0 + w[inside]) - self.material.beta_derivatives(wavelength_nm, 1)[1])
        return out

    def phase_at(self, offset, wavelength_nm):
        self.material.check_range(wavelength(wavelength_nm))
        if self.order is not None or isinstance(self.material, UserMaterial):
            return self.coefficients(wavelength_nm).phase_at(offset)
        w0, (a, b) = omega(wavelength(wavelength_nm)), self.clip(wavelength_nm)
        w = np.clip(np.asarray(offset, float), a * (1 - 1e-12) if a < 0 else a, b * (1 - 1e-12) if b > 0 else b)
        k = self.material.beta_derivatives(wavelength_nm, 1)
        return self.length_mm * (self.material.beta(w0 + w) - k[0] - k[1] * w)


class Stack:
    """Elements passed one after the other; their phases add up."""

    def __init__(self, *elements):
        if len(elements) == 1 and isinstance(elements[0], (list, tuple)):
            elements = tuple(elements[0])
        for e in elements:
            if not isinstance(e, (Slab, SpectralPhase)):
                raise TypeError("a stack holds Slab and SpectralPhase elements")
        self.elements = tuple(elements)

    @property
    def label(self) -> str:
        return " + ".join(e.label for e in self.elements) or "nothing"

    def coefficients(self, wavelength_nm) -> SpectralPhase:
        total = SpectralPhase()
        for e in self.elements:
            total = total + e.coefficients(wavelength_nm)
        return replace(total, label=self.label)

    def _slabs(self):
        return [e for e in self.elements if isinstance(e, Slab)]

    def clip(self, wavelength_nm) -> tuple[float, float]:
        ends = [s.clip(wavelength_nm) for s in self._slabs()]
        return max((a for a, _ in ends), default=-math.inf), min((b for _, b in ends), default=math.inf)

    def outside(self, offset, weight, wavelength_nm):
        found = [c for s in self._slabs() for c in s.outside(offset, weight, wavelength_nm)]
        return tuple(max((c for c in found if c.code == code), key=lambda c: c.value) for code in dict.fromkeys(c.code for c in found))

    def group_delay_at(self, offset, wavelength_nm):
        return sum((e.group_delay_at(offset, wavelength_nm) for e in self.elements), np.zeros_like(np.asarray(offset, float)))

    def phase_at(self, offset, wavelength_nm):
        return sum((e.phase_at(offset, wavelength_nm) for e in self.elements), np.zeros_like(np.asarray(offset, float)))


def compensation(element, wavelength_nm, orders=(2,)) -> SpectralPhase:
    """The phase that cancels the listed Taylor orders (2 = GDD, 3 = TOD, 4 = FOD) of an element.  It is a specified phase, not a device."""
    if not set(orders) <= {2, 3, 4}:
        raise ValueError("orders must be taken from 2, 3 and 4")
    c = element.coefficients(wavelength_nm)
    return SpectralPhase(-c.gdd_fs2 if 2 in orders else 0.0, -c.tod_fs3 if 3 in orders else 0.0, -c.fod_fs4 if 4 in orders else 0.0,
                         label="compensation of order " + ", ".join(map(str, sorted(orders))))


def broadened_fwhm(fwhm_fs, gdd_fs2) -> float:
    """Intensity FWHM of a transform-limited GAUSSIAN pulse after pure GDD; exact for that case, not valid for sech-squared pulses."""
    t, d = read(fwhm_fs, "fs", "fwhm", positive=True), read(gdd_fs2, "fs2", "gdd")
    return t * math.hypot(1, 4 * LN2 * d / t ** 2)


def gdd_from_broadening(fwhm_fs, broadened_fs) -> float:
    """Magnitude of the GDD that stretches a transform-limited Gaussian pulse to ``broadened_fs``.  The width does not tell the sign."""
    t, b = read(fwhm_fs, "fs", "fwhm", positive=True), read(broadened_fs, "fs", "broadened fwhm", positive=True)
    if b < t:
        raise ValueError("a transform-limited pulse cannot become shorter")
    return t ** 2 / (4 * LN2) * math.sqrt((b / t) ** 2 - 1)


def chirp_rate(fwhm_fs, gdd_fs2) -> float:
    """Slope of the instantaneous angular frequency in rad/fs^2 of a Gaussian pulse after pure GDD; positive GDD gives an up-chirp."""
    s2 = read(fwhm_fs, "fs", "fwhm", positive=True) ** 2 / (4 * LN2)
    d = read(gdd_fs2, "fs2", "gdd")
    return d / (s2 * s2 + d * d)
