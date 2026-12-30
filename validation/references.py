"""Reference calculations.  Nothing here imports ultrafastlab: other formulas, other numerical methods, and published numbers."""
import math
from decimal import Decimal as D, getcontext

import numpy as np

getcontext().prec = 60
C = 299.792458                                                              # nm/fs


# ------------------------------------------------------------------------------------------------ pulses
def power(shape, fwhm, t):
    """Unit peak power, written with powers of two and exponentials instead of the forms used in the package."""
    if shape == "gaussian":
        return 2.0 ** (-((2 * t / fwhm) ** 2))
    q = np.exp(np.clip(2 * np.log(1 + math.sqrt(2)) * np.abs(t) / fwhm, 0, 300))
    return (2 / (q + 1 / q)) ** 2


def integral(f, a, b, n=4000):
    """Composite Gauss-Legendre rule with ten nodes per panel."""
    x, w = np.polynomial.legendre.leggauss(10)
    edge = np.linspace(a, b, n // 10 + 1)
    h = np.diff(edge) / 2
    return complex(np.sum(f((edge[:-1] + h)[:, None] + h[:, None] * x) * w * h[:, None]))


def bisect(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = (a + b) / 2
        if (f(m) > 0) == (fa > 0):
            a = m
        else:
            b = m
    return (a + b) / 2


def time_bandwidth(shape):
    """FWHM of the spectrum by a direct Fourier integral of the amplitude, for a pulse of unit width."""
    amp = lambda nu: integral(lambda t: np.sqrt(power(shape, 1.0, t)) * np.cos(2 * math.pi * nu * t), -30, 30).real
    top = amp(0.0) ** 2
    return 2 * bisect(lambda nu: amp(nu) ** 2 - top / 2, 0.0, 1.0)


def pulse_after_phase(shape, fwhm, phase, t):
    """Power at the times t (input peak = 1): spectrum in closed form, inverse transform by quadrature, no FFT."""
    if shape == "gaussian":
        spec, edge = (lambda w: fwhm * math.sqrt(math.pi / (2 * math.log(2))) * np.exp(-(w * fwhm) ** 2 / (8 * math.log(2)))), 16 / fwhm
    else:
        T = fwhm / (2 * math.log(1 + math.sqrt(2)))
        spec, edge = (lambda w: math.pi * T / np.cosh(math.pi * T * w / 2)), 26 / T
    return np.array([abs(integral(lambda w: spec(w) * np.exp(1j * (phase(w) - w * s)), -edge, edge, 12000) / (2 * math.pi)) ** 2 for s in t])


def width_of(p_of_t, guess):
    """FWHM of a single-peaked profile that is a function of time and symmetric about zero."""
    top = p_of_t(0.0)
    return 2 * bisect(lambda t: p_of_t(t) - top / 2, 0.0, 4 * guess)


def gaussian_tod_moments(fwhm, tod):
    """Mean, variance and third central moment of a Gaussian pulse after pure third-order phase.

    From t = i d/dW acting on the spectrum: with v = variance of W of the energy spectrum and a = TOD / 2,
    mean = a v, variance = t0^2 + 2 a^2 v^2, third moment = 8 a^3 v^3 - a / 2.
    """
    s2 = fwhm ** 2 / (8 * math.log(2))                                       # variance of the input power
    v, a = 1 / (4 * s2), tod / 2
    return a * v, s2 + 2 * (a * v) ** 2, 8 * (a * v) ** 3 - a / 2


# ------------------------------------------------------------------------------------------------ materials
SILICA = (("0.6961663", "0.0684043"), ("0.4079426", "0.1162414"), ("0.8974794", "9.896161"))                 # arXiv:1405.4171, Table I
CAF2 = (("0.5675888", "0.050263605"), ("0.4710914", "0.1003909"), ("3.8484723", "34.649040"))                # Li 1980, doi:10.1063/1.555616
# Numbers in circulation for sapphire (ordinary ray).  Their source is NOT verified; they serve only as input for tests of the arithmetic, not as material data.
SAPPHIRE_O = (("1.4313493", "0.0726631"), ("0.65054713", "0.1193242"), ("5.3414021", "18.028251"))


def decimal_beta(terms, w):
    """n w / c in rad/mm with 60 digits; w is a Decimal in rad/fs."""
    pi = D("3.14159265358979323846264338327950288419716939937510582097494459")
    L2 = (2 * pi * D("0.299792458") / w) ** 2
    n2 = 1 + sum(D(b) * L2 / (L2 - D(r) ** 2) for b, r in terms)
    return n2.sqrt() * w / D("0.000299792458")


def decimal_derivatives(terms, wavelength_nm):
    """[beta1 ... beta4] by central differences of ninth-point stencils in 60-digit arithmetic."""
    pi = D("3.14159265358979323846264338327950288419716939937510582097494459")
    w, h = 2 * pi * D("299.792458") / D(str(wavelength_nm)), D("1e-5")
    f = {k: decimal_beta(terms, w + k * h) for k in range(-4, 5)}
    first = sum(D(a) / D(b) * (f[k] - f[-k]) for k, a, b in ((1, 4, 5), (2, -1, 5), (3, 4, 105), (4, -1, 280))) / h
    second = (sum(D(a) / D(b) * (f[k] + f[-k]) for k, a, b in ((1, 8, 5), (2, -1, 5), (3, 8, 315), (4, -1, 560))) - D(205) / D(72) * f[0]) / h ** 2
    third = sum(D(a) / D(b) * (f[k] - f[-k]) for k, a, b in ((1, -61, 30), (2, 169, 120), (3, -3, 10), (4, 7, 240))) / h ** 3
    fourth = (sum(D(a) / D(b) * (f[k] + f[-k]) for k, a, b in ((1, -122, 15), (2, 169, 60), (3, -2, 5), (4, 7, 240))) + D(91) / D(8) * f[0]) / h ** 4
    return [float(v) for v in (first, second, third, fourth)]


def wavelength_form_gvd(terms, wavelength_nm):
    """GVD = L^3 / (2 pi c^2) d2n/dL2 with the second derivative of the index written out by hand."""
    L = wavelength_nm * 1e-3
    b, r2 = np.array([float(x) for x, _ in terms]), np.array([float(x) ** 2 for _, x in terms])
    n = math.sqrt(1 + float(np.sum(b * L * L / (L * L - r2))))
    d1 = float(np.sum(-2 * b * r2 * L / (L * L - r2) ** 2))
    d2 = float(np.sum(2 * b * r2 * (3 * L * L + r2) / (L * L - r2) ** 3))
    return L ** 3 / (2 * math.pi * 0.299792458 ** 2) * (d2 / (2 * n) - d1 ** 2 / (4 * n ** 3)) * 1e3


def water_index(wavelength_nm, celsius=20.0, density=998.207):
    """IAPWS release R9-97 on the refractive index of water, equation 1 and table 1.  Density in kg/m^3."""
    d, T, L2 = density / 1000, (celsius + 273.15) / 273.15, (wavelength_nm * 1e-3 / 0.589) ** 2
    a = (0.244257733, 9.74634476e-3, -3.73234996e-3, 2.68678472e-4, 1.58920570e-3, 2.45934259e-3, 0.900704920, -1.66626219e-2)
    q = d * (a[0] + a[1] * d + a[2] * T + a[3] * L2 * T + a[4] / L2 + a[5] / (L2 - 0.2292020 ** 2) + a[6] / (L2 - 5.432937 ** 2) + a[7] * d * d)
    return math.sqrt((1 + 2 * q) / (1 - q))


def water_gvd(wavelength_nm):
    """GVD from the IAPWS formula by a five-point difference with a step of 5 nm, in fs^2/mm."""
    n = [water_index(wavelength_nm + 5 * k) for k in (-2, -1, 0, 1, 2)]
    d2 = (-n[0] + 16 * n[1] - 30 * n[2] + 16 * n[3] - n[4]) / (12 * 25)
    return wavelength_nm ** 3 / (2 * math.pi * C ** 2) * d2 * 1e6


# Published rounded values, https://www.layertec.de (page "Substrate Materials", table 2, read 2026-12-23): GDD in fs^2/mm and TOD in fs^3/mm
TABLE = {"fused silica": {400: (98, 30), 800: (36, 27), 1064: (16, 44), 1500: (-22, 130), 2000: (-100, 450)},
         "sapphire o": {400: (150, 47), 800: (58, 42), 1064: (29, 65), 1500: (-25, 180), 2000: (-120, 530)},
         "calcium fluoride": {400: (68, 19), 800: (28, 16), 1064: (17, 21), 1500: (1.9, 46), 2000: (-21, 120)}}
UNIT = lambda v: 10.0 ** (math.floor(math.log10(abs(v))) - 1)                # one unit of the second significant digit


# ------------------------------------------------------------------------------------------------ excitation
def four_dimensional(shape, fwhm, energy, waist_um, wavelength_um, order, chirp=0.0):
    """Integral of the irradiance^order over time and the volume of a Gaussian beam, done directly in all coordinates.

    Radial and temporal integrals by quadrature, axial by z = zR tan(u); energy in W fs.  ``chirp`` is the GDD of a Gaussian pulse.
    """
    if chirp:
        fwhm = fwhm * math.sqrt(1 + (4 * math.log(2) * chirp / fwhm ** 2) ** 2)
    norm = integral(lambda t: power(shape, fwhm, t), -30 * fwhm, 30 * fwhm).real
    zr = math.pi * waist_um ** 2 / wavelength_um
    t, wt = np.polynomial.legendre.leggauss(400)
    t, wt = 12 * fwhm * t, 12 * fwhm * wt
    r, wr = np.polynomial.legendre.leggauss(60)
    u, wu = np.polynomial.legendre.leggauss(60)
    u, wu = u * math.pi / 2, wu * math.pi / 2
    total = 0.0
    for a, b in zip(u, wu):
        w = waist_um / math.cos(a)
        rr = 2.5 * w * (r + 1)
        I = energy / norm * power(shape, fwhm, t)[:, None] * 2 / (math.pi * w * w) * np.exp(-2 * (rr / w) ** 2)[None]
        total += b * zr / math.cos(a) ** 2 * float(np.einsum("ij,i,j->", I ** order, wt, 2 * math.pi * rr * 2.5 * w * wr))
    return total
