"""Numerical checks that travel with every sampled pulse."""
from __future__ import annotations

import warnings
from dataclasses import asdict, dataclass

LEVELS = ("ok", "caution", "unreliable")


class SamplingError(ValueError):
    """Raised when a pulse cannot be sampled as requested, or in strict mode when a check fails."""


class SamplingWarning(UserWarning):
    """Issued when a check says that the numbers cannot be trusted."""


@dataclass(frozen=True)
class Check:
    code: str
    level: str
    value: float
    caution: float
    unreliable: float
    message: str

    def as_dict(self) -> dict:
        return asdict(self)


def grade(code: str, value: float, caution: float, unreliable: float, message: str) -> Check:
    value = float(value)
    level = "unreliable" if not value <= unreliable else "caution" if value > caution else "ok"      # NaN is unreliable
    return Check(code, level, value, caution, unreliable, message)


def worst(checks) -> str:
    return max((c.level for c in checks), key=LEVELS.index, default="ok")


def report(checks, strict: bool) -> None:
    bad = [c for c in checks if c.level == "unreliable"]
    if bad:
        text = "; ".join(f"{c.code}: {c.message} ({c.value:.3g}, limit {c.unreliable:g})" for c in bad)
        if strict:
            raise SamplingError(text)
        warnings.warn(text, SamplingWarning, stacklevel=4)
