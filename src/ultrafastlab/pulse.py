"""Transform-limited Gaussian and sech-squared pulses in closed form.

``fwhm_fs`` is always the full width at half maximum of the temporal INTENSITY (power), not of the field amplitude.  For a Gaussian the
amplitude is wider by sqrt(2).  Powers are cycle-averaged; the peak power belongs to the envelope.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np

from .units import C_NM_FS, omega, read, wavelength

LN2 = math.log(2)
_A = 2 * math.acosh(math.sqrt(2))       # intensity FWHM of sech^2(x)
SHAPES = ("gaussian", "sech2")
TIME_BANDWIDTH = {"gaussian": 2 * LN2 / math.pi, "sech2": (_A / math.pi) ** 2}         # 0.4413 and 0.3148, FWHM in time x FWHM in frequency
PEAK_FACTOR = {"gaussian": 2 * math.sqrt(LN2 / math.pi), "sech2": _A / 2}              # 0.9394 and 0.8814, peak power = factor x energy / FWHM
RMS_PER_FWHM = {"gaussian": 1 / math.sqrt(8 * LN2), "sech2": math.pi / (_A * math.sqrt(12))}


def check_shape(shape: str) -> str:
    if shape not in SHAPES:
        raise ValueError(f"pulse shape must be one of {SHAPES}, got {shape!r}")
    return shape


def shape_factor(shape: str, order: int) -> float:
    """Dimensionless g_n = FWHM^(n-1) * integral(P^n dt) / (integral(P dt))^n of a transform-limited pulse."""
    check_shape(shape)
    k = PEAK_FACTOR[shape]
    if shape == "gaussian":
        return k ** (order - 1) / math.sqrt(order)
    return k ** order / _A * math.sqrt(math.pi) * math.gamma(order) / math.gamma(order + 0.5)


def bandwidth_nm(bandwidth_thz, centre_nm, exact: bool = True) -> float:
    """Distance in wavelength of two frequencies placed symmetrically around the centre.

    ``exact=False`` is the narrowband formula lambda^2 dnu / c.  It is too small by the factor 1 - (dnu / 2 nu)^2.
    """
    d, lam = read(bandwidth_thz, "THz", "bandwidth", positive=True) * 1e-3, wavelength(centre_nm)
    nu = C_NM_FS / lam
    if d >= 2 * nu:
        raise ValueError(f"a bandwidth of {1e3 * d:.4g} THz around {1e3 * nu:.4g} THz reaches zero frequency")
    return C_NM_FS * d / (nu * nu - (d * d / 4 if exact else 0.0))


def bandwidth_thz(bandwidth_nm, centre_nm, exact: bool = True) -> float:
    """Inverse of ``bandwidth_nm``: the centre is the mean FREQUENCY of the two edges, not their mean wavelength."""
    d, lam = read(bandwidth_nm, "nm", "bandwidth", positive=True), wavelength(centre_nm)
    nu = C_NM_FS / lam
    if not exact:
        if d >= 2 * lam:
            raise ValueError(f"a bandwidth of {d:.4g} nm around {lam:.4g} nm is not possible")
        return 1e3 * C_NM_FS * d / lam ** 2
    return 1e3 * 2 * (math.sqrt(C_NM_FS ** 2 + (d * nu) ** 2) - C_NM_FS) / d            # positive root of d (nu^2 - x^2/4) = c x


@dataclass(frozen=True)
class Pulse:
    """Transform-limited pulse.  Numbers are in fs, nm and nJ; text such as ``"0.1 ps"`` is converted."""
    shape: str
    fwhm_fs: float
    wavelength_nm: float
    energy_nj: float = 1.0

    def __post_init__(self):
        check_shape(self.shape)
        for name, unit in (("fwhm_fs", "fs"), ("wavelength_nm", "nm"), ("energy_nj", "nJ")):
            object.__setattr__(self, name, read(getattr(self, name), unit, name, positive=True))
        if self.bandwidth_thz >= 2 * self.frequency_thz:
            raise ValueError(f"{self.fwhm_fs:g} fs is too short for a carrier at {self.wavelength_nm:g} nm: the spectrum reaches zero frequency")

    @classmethod
    def from_bandwidth(cls, shape: str, bandwidth, wavelength_nm, energy_nj=1.0) -> "Pulse":
        """Shortest pulse for a spectral FWHM: a number is in nm; text may use nm or THz."""
        lam = wavelength(wavelength_nm)
        try:
            d = bandwidth_thz(bandwidth, lam)
        except ValueError:
            if not isinstance(bandwidth, str) or "Hz" not in bandwidth:
                raise
            d = read(bandwidth, "THz", "bandwidth", positive=True)
        return cls(shape, 1e3 * TIME_BANDWIDTH[check_shape(shape)] / d, lam, energy_nj)

    @property
    def frequency_thz(self) -> float:
        return 1e3 * C_NM_FS / self.wavelength_nm

    @property
    def omega(self) -> float:
        """Carrier in rad/fs."""
        return omega(self.wavelength_nm)

    @property
    def bandwidth_thz(self) -> float:
        """Spectral intensity FWHM on the frequency axis."""
        return 1e3 * TIME_BANDWIDTH[self.shape] / self.fwhm_fs

    @property
    def bandwidth_nm(self) -> float:
        return bandwidth_nm(self.bandwidth_thz, self.wavelength_nm)

    @property
    def peak_power_w(self) -> float:
        return 1e6 * PEAK_FACTOR[self.shape] * self.energy_nj / self.fwhm_fs

    @property
    def cycles(self) -> float:
        """Optical cycles within the intensity FWHM."""
        return self.fwhm_fs * self.frequency_thz * 1e-3

    def average_power_mw(self, repetition_rate_mhz) -> float:
        return self.energy_nj * read(repetition_rate_mhz, "MHz", "repetition rate", positive=True)

    def with_average_power(self, power_mw, repetition_rate_mhz) -> "Pulse":
        """The same pulse with the energy that gives this average power."""
        return replace(self, energy_nj=read(power_mw, "mW", "average power", positive=True)
                       / read(repetition_rate_mhz, "MHz", "repetition rate", positive=True))

    def power_w(self, t_fs):
        x = np.asarray(t_fs, float) / self.fwhm_fs
        with np.errstate(over="ignore"):
            return self.peak_power_w * (np.exp(-4 * LN2 * x * x) if self.shape == "gaussian" else np.cosh(_A * x) ** -2.0)

    def spectral_amplitude(self, offset):
        """A(W) = integral a(t) exp(+i W t) dt in sqrt(W) fs for the angular frequency offset W in rad/fs; real and positive."""
        w, a0 = np.asarray(offset, float), math.sqrt(self.peak_power_w)
        if self.shape == "gaussian":
            s2 = self.fwhm_fs ** 2 / (4 * LN2)
            return a0 * math.sqrt(2 * math.pi * s2) * np.exp(-s2 * w * w / 2)
        T = self.fwhm_fs / _A
        with np.errstate(over="ignore"):
            return a0 * math.pi * T / np.cosh(math.pi * T * w / 2)

    def summary(self) -> dict:
        return {"shape": self.shape, "fwhm_fs": self.fwhm_fs, "wavelength_nm": self.wavelength_nm, "energy_nj": self.energy_nj,
                "time_bandwidth_product": TIME_BANDWIDTH[self.shape], "bandwidth_thz": self.bandwidth_thz, "bandwidth_nm": self.bandwidth_nm,
                "peak_power_kw": self.peak_power_w * 1e-3, "optical_cycles": self.cycles}
