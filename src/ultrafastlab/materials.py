"""Refractive index and its derivatives.  Data with sources: ``data/materials.json``.

Every derivative is exact.  With W_j = 2 pi c / R_j the Sellmeier sum in angular frequency is
    n^2(w) = 1 + sum B_j W_j^2 / (W_j^2 - w^2) = 1 + sum B_j W_j / 2 * [1 / (W_j - w) + 1 / (W_j + w)],
whose m-th derivative is known in closed form.  The derivatives of n follow from those of n^2 by the product rule, and those of the wave
number beta = n w / c from those of n.  No finite differences are used.
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np

from .units import C_MM_FS, omega, read, wavelength

DATA = Path(__file__).resolve().parent / "data" / "materials.json"


class RangeError(ValueError):
    """The wavelength is outside the range in which the data are valid; nothing is extrapolated."""


class PendingDataError(KeyError):
    """No verified coefficients are available for this material."""

    def __str__(self):
        return self.args[0]


@dataclass(frozen=True)
class Material:
    """Sellmeier material: n^2 = 1 + sum B L^2 / (L^2 - R^2) with L and R in um."""
    name: str
    B: tuple
    resonance_um: tuple
    valid_nm: tuple
    temperature_c: float | None = None
    source: str = "user"
    checked: str = ""
    status: str = "user-defined, not verified"
    dispersion_nm: tuple | None = None                       # narrower range in which GVD and higher orders are supported by a second formula
    index_relative_to: str = "not stated"                     # "air" or "vacuum"; never converted

    def __post_init__(self):
        for k in ("B", "resonance_um", "valid_nm"):
            object.__setattr__(self, k, tuple(float(v) for v in getattr(self, k)))
        if len(self.B) != len(self.resonance_um) or not self.B or not all(map(math.isfinite, self.B)) or not all(0 < r < math.inf for r in self.resonance_um):
            raise ValueError("B and resonance_um must be finite and of equal length, with positive resonance wavelengths")
        if self.dispersion_nm:
            object.__setattr__(self, "dispersion_nm", _range(tuple(map(float, self.dispersion_nm))))
        lo, hi = _range(self.valid_nm)
        if any(lo <= 1e3 * r <= hi for r in self.resonance_um):
            raise ValueError("a resonance lies inside the valid range")

    def check_range(self, wavelength_nm) -> None:
        lam = np.asarray(wavelength_nm, float)
        lo, hi = self.valid_nm
        if not np.all((lam >= lo) & (lam <= hi)):
            raise RangeError(f"{self.name}: {np.min(lam):.6g} to {np.max(lam):.6g} nm requested, data valid from {lo:g} to {hi:g} nm" if lam.size > 1
                             else f"{self.name}: {float(lam):.6g} nm requested, data valid from {lo:g} to {hi:g} nm")

    def index(self, wavelength_nm):
        self.check_range(wavelength_nm)
        L2 = (np.asarray(wavelength_nm, float) * 1e-3) ** 2
        n2 = 1 + sum(b * L2 / (L2 - r * r) for b, r in zip(self.B, self.resonance_um))
        if not np.all(n2 >= 1):
            raise ValueError(f"{self.name}: the coefficients give an index below 1")
        return np.sqrt(n2) if np.ndim(wavelength_nm) else float(np.sqrt(n2))

    def beta(self, w):
        """Wave number in rad/mm at the angular frequency ``w`` in rad/fs."""
        return self.index(omega(np.asarray(w, float))) * w / C_MM_FS

    def group_delay_per_mm(self, w):
        """d beta / d w in fs/mm at the angular frequencies ``w`` in rad/fs, in closed form."""
        w = np.asarray(w, float)
        n = self.index(omega(w))
        W = [omega(1e3 * r) for r in self.resonance_um]
        slope = sum(b * v / 2 * ((v - w) ** -2.0 - (v + w) ** -2.0) for b, v in zip(self.B, W)) / (2 * n)
        return (n + w * slope) / C_MM_FS

    def beta_derivatives(self, wavelength_nm, order: int = 4) -> list[float]:
        """[beta, beta1, beta2, ...] in fs^m/mm: phase, group delay, GVD, third and fourth order per length."""
        lam = wavelength(wavelength_nm)
        n = [self.index(lam)]                                                # also checks the range
        w = omega(lam)
        W = [omega(1e3 * r) for r in self.resonance_um]
        for m in range(1, order + 1):
            d = sum(b * v / 2 * math.factorial(m) * ((v - w) ** -(m + 1) + (-1) ** m * (v + w) ** -(m + 1)) for b, v in zip(self.B, W))
            n.append((d - sum(math.comb(m, i) * n[i] * n[m - i] for i in range(1, m))) / (2 * n[0]))
        return [(w * n[m] + (m * n[m - 1] if m else 0.0)) / C_MM_FS for m in range(order + 1)]

    def group_index(self, wavelength_nm) -> float:
        return self.beta_derivatives(wavelength_nm, 1)[1] * C_MM_FS

    def derivative_status(self, wavelength_nm) -> str:
        """Whether GVD and higher orders have support at this wavelength; a valid index does not imply valid derivatives.  See ``status``, too."""
        self.check_range(wavelength(wavelength_nm))
        if not self.dispersion_nm:
            return "no separate range stated"
        lo, hi = self.dispersion_nm
        return ("inside" if lo <= wavelength(wavelength_nm) <= hi else "outside") + f" the stated range of {lo:g} to {hi:g} nm"

    def data(self) -> dict:
        """Origin and limits of the data, for reports: the range of the index and the range of its derivatives are two different things."""
        return {"material": self.name, "index_range_nm": list(self.valid_nm), "derivative_range_nm": list(self.dispersion_nm) if self.dispersion_nm else None,
                "index_relative_to": self.index_relative_to, "temperature_c": self.temperature_c, "status": self.status, "source": self.source}

    def dispersion(self, wavelength_nm) -> dict:
        b = self.beta_derivatives(wavelength_nm)
        return {"material": self.name, "wavelength_nm": wavelength(wavelength_nm), "index": self.index(wavelength(wavelength_nm)),
                "group_index": b[1] * C_MM_FS, "gvd_fs2_per_mm": b[2], "tod_fs3_per_mm": b[3], "fod_fs4_per_mm": b[4],
                "index_relative_to": self.index_relative_to, "derivative_status": self.derivative_status(wavelength_nm)}


@dataclass(frozen=True)
class UserMaterial:
    """Dispersion coefficients per length entered by the user for one wavelength.  Not verified; used only near that wavelength."""
    name: str
    wavelength_nm: float
    gvd_fs2_per_mm: float
    tod_fs3_per_mm: float = 0.0
    fod_fs4_per_mm: float = 0.0
    valid_nm: tuple = (0.0, 0.0)
    source: str = "user"
    status: str = "user-defined, not verified"

    def __post_init__(self):
        for k, unit in (("gvd_fs2_per_mm", "fs2/mm"), ("tod_fs3_per_mm", "fs3/mm"), ("fod_fs4_per_mm", "fs4/mm")):
            object.__setattr__(self, k, read(getattr(self, k), unit, k))
        lam = wavelength(self.wavelength_nm)
        object.__setattr__(self, "wavelength_nm", lam)
        object.__setattr__(self, "valid_nm", _range(tuple(map(float, self.valid_nm)) if any(self.valid_nm) else (0.8 * lam, 1.25 * lam)))

    check_range = Material.check_range

    def derivative_status(self, wavelength_nm) -> str:
        return "entered by the user, not verified"

    def data(self) -> dict:
        return {"material": self.name, "index_range_nm": None, "derivative_range_nm": [self.wavelength_nm, self.wavelength_nm], "index_relative_to": None,
                "temperature_c": None, "status": self.status, "source": self.source}

    def beta_derivatives(self, wavelength_nm, order: int = 4) -> list[float]:
        """Absolute phase and group delay are unknown and returned as NaN."""
        if abs(wavelength(wavelength_nm) - self.wavelength_nm) > 1e-6 * self.wavelength_nm:
            raise RangeError(f"{self.name}: coefficients were entered for {self.wavelength_nm:g} nm only, not for {float(wavelength_nm):g} nm")
        return ([math.nan, math.nan, self.gvd_fs2_per_mm, self.tod_fs3_per_mm, self.fod_fs4_per_mm] + [0.0] * max(0, order - 4))[:order + 1]


def _range(valid) -> tuple:
    lo, hi = valid
    if not 0 < lo < hi < math.inf:
        raise ValueError("valid_nm must be two increasing positive wavelengths")
    return lo, hi


@lru_cache
def _load() -> tuple[dict, dict]:
    d = json.loads(DATA.read_text(encoding="utf-8"))
    out = {}
    for name, m in d["materials"].items():
        r = m.get("resonance_um") or [math.sqrt(v) for v in m["resonance_squared_um2"]]
        out[name] = Material(name, m["B"], r, m["valid_nm"], m["temperature_c"], m["source"], m["checked"], m["status"], m.get("dispersion_nm"),
                             m["index_relative_to"])
    return out, d["pending"]


def material_names() -> list[str]:
    return sorted(_load()[0])


def material(name: str) -> Material:
    known, pending = _load()
    if name in known:
        return known[name]
    if name in pending:
        raise PendingDataError(f"{name}: reference data pending ({pending[name]}). Use UserMaterial or Material with your own verified coefficients")
    raise PendingDataError(f"unknown material {name!r}; available: {', '.join(sorted(known))}")
