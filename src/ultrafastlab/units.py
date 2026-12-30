"""Inputs with units.  A plain number is in the unit of the argument name; text carries its unit, for example ``"100 fs"``."""
from __future__ import annotations

import math
import re

from opticalagent_core.units import LENGTH_TO_MM, UnitError

C_NM_FS = 299.792458                    # speed of light, nm/fs (exact)
C_MM_FS = C_NM_FS * 1e-6

FACTORS = {
    "time": {"as": 1e-3, "fs": 1.0, "ps": 1e3, "ns": 1e6, "us": 1e9, "ms": 1e12, "s": 1e15},
    "frequency": {"Hz": 1e-12, "kHz": 1e-9, "MHz": 1e-6, "GHz": 1e-3, "THz": 1.0, "PHz": 1e3},
    "energy": {"pJ": 1e-3, "nJ": 1.0, "uJ": 1e3, "mJ": 1e6, "J": 1e9},
    "power": {"uW": 1e-6, "mW": 1e-3, "W": 1.0, "kW": 1e3, "MW": 1e6, "GW": 1e9},
    "group delay dispersion": {"fs2": 1.0, "ps2": 1e6},
    "third-order dispersion": {"fs3": 1.0, "ps3": 1e9},
    "fourth-order dispersion": {"fs4": 1.0, "ps4": 1e12},
    "group velocity dispersion": {"fs2/mm": 1.0, "fs2/cm": 0.1, "ps2/m": 1e3, "ps2/km": 1.0},
    "third-order dispersion per length": {"fs3/mm": 1.0, "fs3/cm": 0.1, "ps3/km": 1e3},
    "fourth-order dispersion per length": {"fs4/mm": 1.0, "fs4/cm": 0.1},
    "length": LENGTH_TO_MM,
}
_TEXT = re.compile(r"\s*([-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][-+]?[0-9]+)?)\s*(\S*)\s*")
_SIGNS = str.maketrans({"\u2212": "-", "\u00b5": "u", "\u03bc": "u", "\u00b2": "2", "\u00b3": "3", "\u2074": "4", "^": None})


def _kind(unit: str) -> str:
    for kind, table in FACTORS.items():
        if unit in table:
            return kind
    raise UnitError(f"unknown unit {unit!r}")


def convert(value: float, given: str, wanted: str) -> float:
    a, b = _kind(given), _kind(wanted)
    if a != b:
        raise UnitError(f"cannot convert {a} ({given}) to {b} ({wanted})")
    return value * FACTORS[a][given] / FACTORS[a][wanted]


def read(value, unit: str, name: str = "value", *, positive: bool = False, not_negative: bool = False) -> float:
    """``value`` as a finite float in ``unit``; accepts a number or text with a unit."""
    if isinstance(value, str):
        m = _TEXT.fullmatch(value.translate(_SIGNS))
        if not m:
            raise UnitError(f"{name}: cannot read {value!r}")
        if not m[2]:
            raise UnitError(f"{name}: text {value!r} has no unit; write for example '{value.strip()} {unit}'")
        try:
            value = convert(float(m[1]), m[2], unit)
        except UnitError as e:
            raise UnitError(f"{name}: {e}") from None
    if isinstance(value, (bool, complex)) or value is None:
        raise ValueError(f"{name} must be a number or text with a unit, got {value!r}")
    try:
        value = float(value)
    except TypeError:
        raise ValueError(f"{name} must be a number or text with a unit, got {value!r}") from None
    if not math.isfinite(value):
        raise ValueError(f"{name} must be finite")
    if positive and not value > 0 or not_negative and value < 0:
        raise ValueError(f"{name} must {'be greater than zero' if positive else 'not be negative'}, got {value:g} {unit}")
    return value


def wavelength(value, name: str = "wavelength") -> float:
    """Vacuum wavelength in nm."""
    return read(value, "nm", name, positive=True)


def omega(wavelength_nm):
    """Angular frequency in rad/fs from the vacuum wavelength in nm, or the other way round."""
    return 2 * math.pi * C_NM_FS / wavelength_nm
