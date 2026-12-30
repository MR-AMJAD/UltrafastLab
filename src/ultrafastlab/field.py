"""Sampled complex pulse envelope and its spectrum.

Convention: the real field is Re[a(t) exp(-i w0 t)], so a positive offset W means a higher optical frequency w0 + W and
    A(W) = integral a(t) exp(+i W t) dt,      a(t) = 1/(2 pi) integral A(W) exp(-i W t) dW.
A passive element multiplies A by exp(+i phi(W)); its group delay is +d phi / d W.  |a|^2 is the power in W, |A|^2 / (2 pi) the energy per
angular frequency (W fs^2; 1 W fs = 1e-6 nJ).  Many books use the opposite sign of i; group delay and dispersion coefficients are the same.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from .checks import SamplingError, grade, report, worst
from .pulse import RMS_PER_FWHM, Pulse
from .units import C_NM_FS, omega, read

MAX_SAMPLES = 2 ** 21
MOMENT_CHECKS = ("temporal moments", "temporal skewness", "ends of the time window", "ends of the spectrum")
MAX_TAIL_SAMPLES = 2 ** 19          # the automatic grid does not grow beyond this only to hold weak, far-travelling spectral tails
TAIL = 1e-11                        # share of the second moment in time that may lie outside the automatic window; 1000 times more for the third


@dataclass(frozen=True)
class TimeGrid:
    """``samples`` equal steps of ``step_fs``; time zero lies on sample ``samples // 2``."""
    samples: int
    step_fs: float

    def __post_init__(self):
        if isinstance(self.samples, bool) or int(self.samples) != self.samples or self.samples < 16 or self.samples % 2:
            raise ValueError("samples must be an even whole number of at least 16")
        if self.samples > MAX_SAMPLES:
            raise SamplingError(f"{self.samples} samples exceed the limit of {MAX_SAMPLES}: the pulse is stretched too far for its bandwidth")
        object.__setattr__(self, "samples", int(self.samples))
        object.__setattr__(self, "step_fs", read(self.step_fs, "fs", "step", positive=True))

    @property
    def window_fs(self) -> float:
        return self.samples * self.step_fs

    @property
    def t(self) -> np.ndarray:
        return (np.arange(self.samples) - self.samples // 2) * self.step_fs

    @property
    def step_omega(self) -> float:
        return 2 * math.pi / self.window_fs

    @property
    def offset(self) -> np.ndarray:
        """Angular frequency offsets W in rad/fs, increasing."""
        return (np.arange(self.samples) - self.samples // 2) * self.step_omega


def suggest_grid(pulse: Pulse, phase=None, points: int = 24) -> TimeGrid:
    """Grid with ``points`` samples per transform-limited FWHM and room for the group delays of ``phase`` (an object with ``phase_at``).

    Two rules set the window.  It holds every spectral part above 1e-7 of the maximum, and it holds weaker parts too as long as their energy times the
    second or third power of their delay counts for the moments of the pulse.  The second rule stops at ``MAX_TAIL_SAMPLES``; the checks of the
    field then tell whether the moments can be trusted.
    """
    if points < 4:
        raise ValueError("points must be at least 4")
    span = far = 0.0
    if phase is not None:
        edge = (4.9 if pulse.shape == "gaussian" else 10.0) * math.pi * pulse.bandwidth_thz * 1e-3          # down to 1e-7 of the spectral maximum, as in the check
        edge = min(edge, 0.9 * pulse.omega)
        w = np.linspace(-edge, edge, 801)
        if hasattr(phase, "clip"):
            w = np.clip(w, *phase.clip(pulse.wavelength_nm))
        w = np.unique(w)
        p = phase.phase_at(w, pulse.wavelength_nm)
        span = float(np.abs(np.gradient(p, w)).max())
        far = _tail_delay(pulse, phase, math.pi * points / pulse.fwhm_fs)
    size = lambda delay: 2 ** math.ceil(math.log2(2 * (1.25 * delay + 12 * pulse.fwhm_fs) * points / pulse.fwhm_fs))
    n = size(span)
    if far > span:
        n = max(n, min(size(far), MAX_TAIL_SAMPLES))
    return TimeGrid(n, pulse.fwhm_fs / points)


def _tail_delay(pulse: Pulse, phase, limit: float) -> float:
    """Delay beyond which the spectral parts up to the offset ``limit`` no longer count for the second and third moment in time (see ``TAIL``)."""
    w = np.linspace(-limit, limit, 8001)
    d, s = np.abs(_delay(phase, w, pulse.wavelength_nm)), pulse.spectral_amplitude(w) ** 2
    s, order = s / s.sum(), np.argsort(d)
    d, s = d[order], s[order]
    own, i = RMS_PER_FWHM[pulse.shape] * pulse.fwhm_fs, 0
    rms = math.sqrt(own ** 2 + float((s * d * d).sum()))
    for k, share in ((2, TAIL), (3, 1e3 * TAIL)):
        rest = np.cumsum((s * (d / rms) ** k)[::-1])[::-1]                    # contribution of this and all longer delays
        i = max(i, int(np.count_nonzero(rest > share)))
    return float(d[min(i, d.size - 1)])


def _delay(phase, w, wavelength_nm) -> np.ndarray:
    """Group delay in fs of an element, or of phase samples on the equally spaced offsets ``w``."""
    if hasattr(phase, "group_delay_at"):
        return np.asarray(phase.group_delay_at(w, wavelength_nm), float)
    p = np.asarray(phase.phase_at(w, wavelength_nm) if hasattr(phase, "phase_at") else phase, float)
    h, d = float(w[1] - w[0]), np.gradient(p, w, edge_order=2)
    d[2:-2] = (8 * (p[3:-1] - p[1:-3]) - (p[4:] - p[:-4])) / (12 * h)          # exact for phases up to fourth order
    return d


def crossings(x, y, level: float) -> tuple[float, float]:
    """First and last position where the sampled curve crosses ``level``, by cubic interpolation; NaN at the edge of the range."""
    y = np.asarray(y, float)
    above = np.nonzero(y >= level)[0]
    if not above.size or above[0] == 0 or above[-1] == y.size - 1:
        return math.nan, math.nan

    def root(i, rising):                                                            # crossing between samples i and i + 1
        j = min(max(i - 1, 0), y.size - 4)
        s = np.arange(4) + j - i
        c = np.polyfit(s, y[j:j + 4] - level, 3)
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if (np.polyval(c, mid) < 0) == rising:
                lo = mid
            else:
                hi = mid
        return float(x[i] + lo * (x[i + 1] - x[i]))
    return root(above[0] - 1, True), root(above[-1], False)


def fwhm(x, y) -> float:
    """Distance of the outermost crossings of half the largest sample.  For a pulse with satellites above one half this spans all of them."""
    a, b = crossings(x, y, 0.5 * _peak(y))
    return abs(b - a)


def _peak(y) -> float:
    """Maximum of the parabola through the largest sample and its neighbours."""
    y = np.asarray(y, float)
    i = int(np.argmax(y))
    if not 0 < i < y.size - 1:
        return float(y[i])
    a, b, c = y[i - 1:i + 2]
    d = a - 2 * b + c
    return float(b - (a - c) ** 2 / (8 * d)) if d < 0 else float(b)


@dataclass(frozen=True)
class PulseField:
    """Envelope around the carrier ``wavelength_nm``, held as its spectrum A(W) in sqrt(W) fs on ``grid.offset``."""
    grid: TimeGrid
    spectrum: np.ndarray
    wavelength_nm: float
    checks: tuple = field(default=(), compare=False)
    history: tuple = field(default=(), compare=False)
    applied: np.ndarray | None = field(default=None, compare=False, repr=False)     # sum of the applied phases, for the wrap-around check
    delay: np.ndarray | None = field(default=None, compare=False, repr=False)       # sum of their group delays in fs, for the check of the moments

    # ---------------------------------------------------------------------------------------------- creation
    @classmethod
    def from_pulse(cls, pulse: Pulse, grid: TimeGrid | None = None, phase=None, strict: bool = False) -> "PulseField":
        """Transform-limited pulse on a grid; with ``phase`` the grid is made large enough for it, and the phase is applied."""
        grid = grid or suggest_grid(pulse, phase)
        f = cls(grid, pulse.spectral_amplitude(grid.offset).astype(complex), pulse.wavelength_nm, history=("transform-limited pulse",))
        return f._checked(strict) if phase is None else f.apply(phase, strict)

    @classmethod
    def from_envelope(cls, t_fs, amplitude, wavelength_nm, strict: bool = False) -> "PulseField":
        """From equally spaced samples of the complex envelope in sqrt(W)."""
        t, a = np.asarray(t_fs, float), np.asarray(amplitude, complex)
        if t.ndim != 1 or t.shape != a.shape or not (np.all(np.isfinite(t)) and np.all(np.isfinite(a))):
            raise ValueError("time and amplitude must be finite one-dimensional arrays of equal length")
        g = TimeGrid(t.size, float(t[1] - t[0]))
        if np.abs(t - g.t).max() > 1e-6 * g.step_fs:
            raise ValueError("time samples must be equally spaced with zero at index n // 2")
        if not np.any(a):
            raise ValueError("the pulse has no energy")
        lam = read(wavelength_nm, "nm", "wavelength", positive=True)
        return cls(g, _to_spectrum(a, g), lam, history=("sampled envelope",))._checked(strict)

    # ---------------------------------------------------------------------------------------------- representations
    @property
    def omega0(self) -> float:
        return omega(self.wavelength_nm)

    @property
    def envelope(self) -> np.ndarray:
        """Complex amplitude a(t) in sqrt(W)."""
        g = self.grid
        return _to_time(self.spectrum, g)

    @property
    def power_w(self) -> np.ndarray:
        """Cycle-averaged power |a(t)|^2, the temporal intensity profile."""
        return np.abs(self.envelope) ** 2

    def spectral_density(self, axis: str = "nm", floor: float = 0.0) -> tuple[np.ndarray, np.ndarray]:
        """(axis values, energy density) on an increasing axis: nJ per rad/fs, nJ per THz or nJ per nm.

        The energy between two limits is the same on every axis: S_nu = 2 pi S_w and S_lambda = S_w 2 pi c / lambda^2 (Jacobian).
        Frequencies at or below zero have no wavelength and are left out.  ``floor`` drops samples below this part of the maximum.
        """
        w, s = self.grid.offset + self.omega0, np.abs(self.spectrum) ** 2 / (2 * math.pi) * 1e-6
        keep = (w > 0) & (s >= floor * s.max())
        w, s = w[keep], s[keep]
        if axis == "rad/fs":
            return w, s
        if axis == "THz":
            return 1e3 * w / (2 * math.pi), s * 2 * math.pi * 1e-3
        if axis == "nm":
            lam = omega(w)
            return lam[::-1], (s * 2 * math.pi * C_NM_FS / lam ** 2)[::-1]
        raise ValueError("axis must be 'nm', 'THz' or 'rad/fs'")

    def spectral_phase(self, floor: float = 1e-6) -> tuple[np.ndarray, np.ndarray]:
        """(offset W in rad/fs, unwrapped phase in rad, zero at the carrier) where the density is above ``floor`` of its maximum."""
        s = np.abs(self.spectrum) ** 2
        i = np.nonzero(s >= floor * s.max())[0]
        q = slice(i[0], i[-1] + 1)
        w, p = self.grid.offset[q], np.unwrap(np.angle(self.spectrum[q]))
        return w, p - np.interp(0.0, w, p)

    # ---------------------------------------------------------------------------------------------- numbers
    @property
    def energy_nj(self) -> float:
        """Energy from the time samples."""
        return float(self.power_w.sum() * self.grid.step_fs * 1e-6)

    @property
    def spectral_energy_nj(self) -> float:
        """Energy from the spectrum; equal to ``energy_nj`` by Parseval's theorem."""
        return float((np.abs(self.spectrum) ** 2).sum() * self.grid.step_omega / (2 * math.pi) * 1e-6)

    @property
    def peak_power_w(self) -> float:
        return _peak(self.power_w)

    @property
    def fwhm_fs(self) -> float:
        return fwhm(self.grid.t, self.power_w)

    @property
    def bandwidth_thz(self) -> float:
        return 1e3 * fwhm(self.grid.offset, np.abs(self.spectrum) ** 2) / (2 * math.pi)

    @property
    def bandwidth_nm(self) -> float:
        """FWHM of the density per wavelength; it differs a little from the converted frequency width, because the Jacobian tilts the curve."""
        return fwhm(*self.spectral_density("nm"))

    def moments(self) -> dict:
        """Centre, standard deviation (rms width) and skewness of the sampled power profile.  ``rms_fs`` squared is the variance.

        The moments weigh weak, distant parts strongly.  ``status`` is "converged" when all
        ``moment_checks`` are ok and "unresolved" otherwise, even if FWHM and peak power are right.
        """
        ok = self.moment_checks and all(c.level == "ok" for c in self.moment_checks)
        return _moments(self.grid.t, self.power_w) | {"status": "converged" if ok else "unresolved"}

    @property
    def moment_checks(self) -> tuple:
        """The latest checks of mean delay, rms width and skewness."""
        return tuple(c for c in self.checks if c.code in MOMENT_CHECKS)

    def spectral_moments(self) -> dict:
        """The same three numbers from the spectrum and the group delays of the applied phases.

        With A = B exp(i phi) the time operator is t A = (phi' B - i dB/dW) exp(i phi).  Only the undispersed pulse B has to fit into the time window, so
        a tail that wraps around does not falsify the result.  Limits: the frequency window, and for a field made from samples, those samples.
        """
        mean, rms, skew = _operator_moments(*self._parts())
        return {"mean_fs": mean, "rms_fs": rms, "skewness": skew}

    def _parts(self):
        """(B, t B, t t B) without the common phase, each on ``grid.offset``."""
        g, t = self.grid, self.grid.t
        b = self.spectrum.copy() if self.applied is None else self.spectrum * np.exp(-1j * self.applied)

        def step(x):
            y = _to_time(x, g)
            y *= t
            y = _to_spectrum(y, g)
            if self.delay is not None:
                y += self.delay * x
            return y
        one = step(b)
        return b, one, step(one)

    def power_integral(self, order: int) -> float:
        """Integral of the power to this order over time, in W^n fs."""
        return float((self.power_w ** order).sum() * self.grid.step_fs)

    def instantaneous_frequency(self, floor: float = 1e-3) -> tuple[np.ndarray, np.ndarray]:
        """(time in fs, frequency in THz) where the power is above ``floor`` of its maximum."""
        a, t = self.envelope, self.grid.t
        i = np.nonzero(np.abs(a) ** 2 >= floor * (np.abs(a) ** 2).max())[0]
        q = slice(i[0], i[-1] + 1)
        return t[q], 1e3 * (self.omega0 - np.gradient(np.unwrap(np.angle(a[q])), t[q])) / (2 * math.pi)

    @property
    def status(self) -> str:
        return worst(self.checks)

    def summary(self) -> dict:
        m = self.moments()
        return {"energy_nj": self.energy_nj, "fwhm_fs": self.fwhm_fs, "rms_fs": m["rms_fs"], "rms_status": m["status"], "peak_power_kw": self.peak_power_w * 1e-3,
                "bandwidth_thz": self.bandwidth_thz, "bandwidth_nm": self.bandwidth_nm, "time_bandwidth_product": self.fwhm_fs * self.bandwidth_thz * 1e-3,
                "numerical_status": self.status}

    # ---------------------------------------------------------------------------------------------- operations
    def apply(self, phase, strict: bool = False) -> "PulseField":
        """Multiply by exp(i phase).  ``phase`` is a ``SpectralPhase``, ``Slab`` or ``Stack``, or an array in rad on ``grid.offset``."""
        extra, w = (), self.grid.offset
        if hasattr(phase, "phase_at"):
            if hasattr(phase, "outside"):
                extra = phase.outside(w, np.abs(self.spectrum) ** 2, self.wavelength_nm)
            p, label = phase.phase_at(w, self.wavelength_nm), phase.label
        else:
            p, label = np.asarray(phase, float), "user phase"
            if p.shape != w.shape or not np.all(np.isfinite(p)):
                raise ValueError("a phase array must be finite and match grid.offset")
        kept = tuple(c for c in self.checks if c.code in ("outside material range", "material dispersion data", "material dispersion spectrum"))
        d = _delay(phase, w, self.wavelength_nm)
        new = replace(self, spectrum=self.spectrum * np.exp(1j * p), checks=kept + extra, history=self.history + (label,),
                      applied=p if self.applied is None else self.applied + p,
                      delay=d if self.delay is None else self.delay + d)
        return new._checked(strict)

    def with_energy(self, energy_nj) -> "PulseField":
        """The same pulse scaled to another energy."""
        e = read(energy_nj, "nJ", "energy", positive=True)
        return replace(self, spectrum=self.spectrum * math.sqrt(e / self.spectral_energy_nj))

    def _moment_checks(self, p, k) -> tuple:
        """Are mean, rms width and skewness converged?  They depend on parts far too weak to show in the FWHM or in the energy."""
        t, got = self.grid.t, _moments(self.grid.t, p)
        b, one, two = self._parts()
        mean, rms, skew = _operator_moments(b, one, two)
        del two
        width = rms if rms > 0 else math.nan
        b *= mean
        one -= b
        moved = np.abs(one) ** 2                         # spectral density of the variance
        lost = moved[:k].sum() + moved[-k:].sum() + moved[k:-k][self.grid.offset[k:-k] <= -self.omega0].sum()
        far = (t - got["mean_fs"]) ** 2 * p
        return (grade("temporal moments", max(abs(got["rms_fs"] / width - 1), abs(got["mean_fs"] - mean) / width), 1e-7, 1e-3,
                      "difference of rms width or mean delay between the time samples and the spectrum, relative to the rms width; use a longer time window"),
                grade("temporal skewness", abs(got["skewness"] - skew), 1e-5, 1e-2, "difference of the skewness between the time samples and the spectrum; use a longer time window"),
                grade("ends of the time window", (far[:k].sum() + far[-k:].sum()) / far.sum(), 1e-7, 1e-3,
                      "share of the temporal variance near the ends of the time window; use more samples"),
                grade("ends of the spectrum", lost / moved.sum(), 1e-7, 1e-3,
                      "share of the temporal variance carried by the ends of the frequency window or by frequencies at or below zero; use a smaller step"))

    def _checked(self, strict: bool) -> "PulseField":
        g, s, p = self.grid, np.abs(self.spectrum) ** 2, self.power_w
        k = max(1, g.samples // 40)
        edge = lambda v: (v[:k].sum() + v[-k:].sum()) / v.sum()
        width = fwhm(g.t, p)
        i = np.nonzero(s >= 1e-7 * s.max())[0]
        q = slice(i[0], i[-1] + 1)
        extra = 0.0 if self.applied is None else self.applied[q]               # counted without the 2 pi ambiguity
        z = self.spectrum[q] * np.exp(-1j * extra)
        turn = np.abs(np.angle(z[1:] * np.conj(z[:-1])) + np.diff(extra * np.ones(z.size))).max() / math.pi if z.size > 1 else math.nan
        new = (grade("time window", edge(p), 1e-8, 1e-4, "share of the energy near the ends of the time window; use more samples"),
               grade("spectral window", edge(s), 1e-8, 1e-4, "share of the energy near the ends of the frequency window; use a smaller step"),
               grade("samples per FWHM", g.step_fs / width, 1 / 8, 1 / 4, "time step divided by the pulse width; use a smaller step"),
               grade("group delay", turn, 0.8, 0.95, "largest delay of a spectral component divided by half the window; beyond 1 the pulse wraps around"),
               grade("zero frequency", s[g.offset <= -self.omega0].sum() / s.sum(), 1e-12, 1e-6,
                     "share of the energy at or below zero frequency; the envelope description fails"),
               *self._moment_checks(p, k))
        checks = self.checks + new
        report(new, strict)
        return replace(self, checks=checks)


def _moments(t, p) -> dict:
    p = p / p.sum()
    m = float((t * p).sum())
    v = float(((t - m) ** 2 * p).sum())
    return {"mean_fs": m, "rms_fs": math.sqrt(v), "skewness": float(((t - m) ** 3 * p).sum()) / v ** 1.5}


def _operator_moments(b, one, two):
    norm = float(np.vdot(b, b).real)
    m1, m2, m3 = float(np.vdot(b, one).real) / norm, float(np.vdot(one, one).real) / norm, float(np.vdot(one, two).real) / norm
    v = m2 - m1 ** 2
    if not v > 0:
        return m1, math.nan, math.nan
    return m1, math.sqrt(v), (m3 - 3 * m1 * m2 + 2 * m1 ** 3) / v ** 1.5


def _to_time(s, g: TimeGrid) -> np.ndarray:
    a = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(s)))
    a /= g.window_fs
    return a


def _to_spectrum(a, g: TimeGrid) -> np.ndarray:
    s = np.fft.fftshift(np.fft.ifft(np.fft.ifftshift(a)))
    s *= g.window_fs
    return s
