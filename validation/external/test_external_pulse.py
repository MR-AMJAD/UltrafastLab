"""Opt-in comparison of UltrafastLab with LASY and PyNLO.  Not part of the normal test run and not a dependency of the package.

    set EXTERNAL_REFERENCE=1, then  python -m pytest -rs test_external_pulse.py

UP-05  rms width under strong fourth order on the automatic grid (LASY)
UP-13  dispersion of a glass block in 25 steps (PyNLO), envelope without a fitted delay and constant phase
Numerical comparison only.  Both programs receive the same pulse and, in UP-13, the same dispersion coefficients.
"""
import contextlib
import importlib.util
import io
import math
import os

import pytest

if os.environ.get("EXTERNAL_REFERENCE") != "1":
    pytest.skip("opt-in: set EXTERNAL_REFERENCE=1", allow_module_level=True)
need = lambda *names: [m for m in names if importlib.util.find_spec(m) is None]
if need("ultrafastlab"):
    pytest.skip("not installed: ultrafastlab", allow_module_level=True)

import numpy as np
import ultrafastlab as ul

SPEED = 299792458.0
ACOSH = 2 * math.acosh(math.sqrt(2))


def sech(p, t):
    return math.sqrt(p.peak_power_w) / np.cosh(np.clip(ACOSH * t / p.fwhm_fs, -700, 700)) + 0j


@pytest.mark.skipif(bool(need("lasy")), reason="not installed: lasy")
def test_up05_rms_width_on_the_automatic_grid():
    from lasy.laser import Laser
    from lasy.optical_elements import PolynomialSpectralPhase
    from lasy.profiles import CombinedLongitudinalTransverseProfile
    from lasy.profiles.longitudinal import GaussianLongitudinalProfile
    from lasy.profiles.transverse import GaussianTransverseProfile
    from lasy.utils.laser_utils import get_duration
    p = ul.Pulse("sech2", 40, 900, 1.0)
    f = ul.PulseField.from_pulse(p, phase=ul.SpectralPhase(fod_fs4=2e6))
    g, lam = ul.TimeGrid(4 * max(f.grid.samples, 131072), f.grid.step_fs), 900e-9
    shape = CombinedLongitudinalTransverseProfile(lam, (1, 0), GaussianLongitudinalProfile(lam, 40e-15 / math.sqrt(2 * math.log(2)), 0.0), GaussianTransverseProfile(1e-3), laser_energy=1e-9)
    L = Laser("rt", (0.0, g.t[0] * 1e-15), (3e-3, g.t[-1] * 1e-15), (24, g.samples), shape)
    r = np.abs(L.grid.get_temporal_field()[0, :, g.samples // 2])
    L.grid.set_temporal_field((r[:, None] / r[0] * sech(p, g.t)[None, :])[None])
    L.apply_optics(PolynomialSpectralPhase(2 * math.pi * SPEED / lam, gdd=0.0, tod=0.0, fod=2e6 * 1e-60))
    want, m = float(get_duration(L.grid, "rt")) * 1e15, f.moments()
    assert m["status"] == "converged" and math.isfinite(want) and abs(m["rms_fs"] / want - 1) <= 1e-6


@pytest.fixture
def old_names(monkeypatch):
    """PyNLO 0.1.2 (2018) asks for names that NumPy and SciPy have removed.  They exist during this test only; its files are not changed."""
    import scipy.misc
    import scipy.special
    monkeypatch.setattr(scipy.misc, "factorial", scipy.special.factorial, raising=False)
    for name, new in (("float", float), ("int", int), ("complex", complex)):
        if name not in np.__dict__:
            monkeypatch.setattr(np, name, new, raising=False)


@pytest.mark.skipif(bool(need("pynlo")), reason="not installed: pyNLO")
def test_up13_glass_in_small_steps(old_names):
    from pynlo.interactions.FourWaveMixing.SSFM import SSFM
    from pynlo.light.PulseBase import Pulse
    from pynlo.media.fibers.fiber import FiberInstance
    p = ul.Pulse("sech2", 70, 1550, 1.0)
    f, b = ul.PulseField.from_pulse(p, phase=ul.Slab("fused silica", 100, order=4)), ul.material("fused silica").beta_derivatives(1550)
    q = Pulse(frep_MHz=1.0, n=f.grid.samples)
    q.set_center_wavelength_nm(1550)
    q.set_time_window_ps(f.grid.window_fs * 1e-3)
    q.set_AT(sech(p, f.grid.t))
    glass = FiberInstance()
    glass.generate_fiber(0.1, center_wl_nm=1550, betas=(b[2] * 1e-3, b[3] * 1e-6, b[4] * 1e-9), gamma_W_m=0.0)
    with contextlib.redirect_stdout(io.StringIO()):
        r = SSFM(local_error=0.005, USE_SIMPLE_RAMAN=True, disable_Raman=True, disable_self_steepening=True).propagate(q, glass, 25)[3].AT
    A, B = np.fft.ifft(f.envelope), np.fft.ifft(r)
    w = 2 * np.pi * np.fft.fftfreq(f.grid.samples, f.grid.step_fs)
    g = abs(B) ** 2 / (abs(B) ** 2).sum()
    mean = (g * w).sum()
    delay = (g * (w - mean) * np.angle(A * np.conj(B))).sum() / (g * (w - mean) ** 2).sum()
    B = B * np.exp(1j * w * delay)
    turn = np.vdot(B, A)
    error = np.linalg.norm(A - turn / abs(turn) * B) / np.linalg.norm(B)
    assert abs(delay) < 0.01 * f.grid.step_fs, "the fitted delay is no longer a rounding effect of the reference"
    assert math.isfinite(error) and error <= 1e-6
