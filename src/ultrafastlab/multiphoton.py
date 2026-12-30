"""Relative n-photon excitation of two pulse trains, with the temporal factor kept apart from the spatial one.

With the power P(t) and a focus whose shape does not change during the pulse, the irradiance is I(r, t) = P(t) h(r), where h is the irradiance
per unit power.  The time-averaged excitation of order n is then proportional to

    f * integral P^n dt * integral h^n dV  =  f * U^n * C_n * G_n,     C_n = integral P^n dt / (integral P dt)^n.

C_n (here ``concentration``, in fs^(1-n)) holds ALL temporal effects and G_n (``SpatialFactor`` in ``focal``) ALL spatial ones.  The energy U enters
once.  Using the peak power together with C_n, or a peak irradiance together with G_n, would count the same factor twice; ``compare`` therefore
accepts only these separate factors.  Only ratios are returned: cross-sections, concentrations and detection are unknown to this package.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .field import PulseField
from .pulse import Pulse, shape_factor as closed_form
from .units import read

HELD = ("pulse energy", "average power", "repetition rate")


def check_order(order) -> int:
    if isinstance(order, bool) or order not in (1, 2, 3):
        raise ValueError("order must be 1, 2 or 3")
    return int(order)


def concentration(pulse, order: int) -> float:
    """C_n = integral P^n dt / (integral P dt)^n in fs^(1-n).  For a ``PulseField`` it is integrated from the samples, for a ``Pulse`` it is exact."""
    n = check_order(order)
    if isinstance(pulse, Pulse):
        return closed_form(pulse.shape, n) / pulse.fwhm_fs ** (n - 1)
    if isinstance(pulse, PulseField):
        return pulse.power_integral(n) / pulse.power_integral(1) ** n
    raise TypeError("a Pulse or PulseField is needed")


def shape_factor(pulse, order: int) -> float:
    """g_n = FWHM^(n-1) C_n, a pure number that depends on the pulse shape only."""
    return concentration(pulse, order) * pulse.fwhm_fs ** (check_order(order) - 1)


@dataclass(frozen=True)
class Excitation:
    """A train of equal pulses.  The energy comes from the pulse."""
    pulse: Pulse | PulseField
    repetition_rate_mhz: float

    def __post_init__(self):
        if not isinstance(self.pulse, (Pulse, PulseField)):
            raise TypeError("pulse must be a Pulse or a PulseField")
        object.__setattr__(self, "repetition_rate_mhz", read(self.repetition_rate_mhz, "MHz", "repetition rate", positive=True))
        if self.pulse.fwhm_fs * 1e-9 * self.repetition_rate_mhz > 0.1:
            raise ValueError("the pulses overlap: the width is more than a tenth of the time between pulses")

    @property
    def energy_nj(self) -> float:
        return self.pulse.energy_nj

    @property
    def average_power_mw(self) -> float:
        return self.energy_nj * self.repetition_rate_mhz

    @property
    def status(self) -> str:
        return getattr(self.pulse, "status", "ok")


def compare(reference: Excitation, other: Excitation, order: int, held, spatial=None) -> dict:
    """Excitation of ``other`` divided by that of ``reference``, split into factors.

    ``held`` names what the comparison keeps fixed: one or more of 'pulse energy', 'average power', 'repetition rate'.  It is checked, because the
    same change of the pulse means something different under each condition.  ``spatial`` is a pair of ``SpatialFactor`` (reference, other); without
    it both pulses are taken to have the same focus.
    """
    n = check_order(order)
    names = (held,) if isinstance(held, str) else tuple(held)
    if not names or not set(names) <= set(HELD):
        raise ValueError(f"held must name one or more of {HELD}")
    values = {"pulse energy": lambda e: e.energy_nj, "average power": lambda e: e.average_power_mw, "repetition rate": lambda e: e.repetition_rate_mhz}
    for k in names:
        a, b = values[k](reference), values[k](other)
        if not math.isclose(a, b, rel_tol=1e-6):
            raise ValueError(f"the {k} is not the same in both cases: {a:.6g} and {b:.6g}")
    out = {"order": n, "held": list(names), "rate_factor": other.repetition_rate_mhz / reference.repetition_rate_mhz,
           "energy_factor": (other.energy_nj / reference.energy_nj) ** n,
           "temporal_factor": concentration(other.pulse, n) / concentration(reference.pulse, n), "spatial_factor": 1.0, "spatial_model": "same focus assumed"}
    if spatial is not None:
        from .focal import SpatialFactor
        try:
            a, b = spatial
        except (TypeError, ValueError):
            raise TypeError("spatial must be a pair of SpatialFactor (reference, other)") from None
        if not (isinstance(a, SpatialFactor) and isinstance(b, SpatialFactor)):
            raise TypeError("spatial needs SpatialFactor objects; a bare number could already contain the pulse length or the power")
        if a.order != n or b.order != n:
            raise ValueError("the spatial factors belong to another order")
        if (a.model, a.kind) != (b.model, b.kind):
            raise ValueError(f"spatial factors of different models cannot be compared: {a.model}, {a.kind} and {b.model}, {b.kind}")
        out |= {"spatial_factor": b.value / a.value, "spatial_model": f"{a.model}, {a.kind}"}
    out["relative_excitation"] = out["rate_factor"] * out["energy_factor"] * out["temporal_factor"] * out["spatial_factor"]
    out["numerical_status"] = max((reference.status, other.status), key=("ok", "caution", "unreliable").index)
    return out
