"""References for the scope study.  Nothing here imports the package and nothing uses a Fourier transform."""
import math
from decimal import Decimal as D

import numpy as np

from . import references as main

# n^2 = 1 + sum B L^2 / (L^2 - C), L in um, as listed in the refractiveindex.info database (CC0).  Four temperatures of Daimon and Masumura (2007) and,
# from other measurements, Kedenburg et al. (2012), distilled water at 20 C, 500 to 1600 nm.
DAIMON = {19.0: (("5.672526103E-1", "5.085550461E-3"), ("1.736581125E-1", "1.814938654E-2"), ("2.121531502E-2", "2.617260739E-2"), ("1.138493213E-1", "1.073888649E1")),
          20.0: (("5.684027565E-1", "5.101829712E-3"), ("1.726177391E-1", "1.821153936E-2"), ("2.086189578E-2", "2.620722293E-2"), ("1.130748688E-1", "1.069792721E1")),
          21.5: (("5.689093832E-1", "5.110301794E-3"), ("1.719708856E-1", "1.825180155E-2"), ("2.062501582E-2", "2.624158904E-2"), ("1.123965424E-1", "1.067505178E1")),
          24.0: (("5.666959820E-1", "5.084151894E-3"), ("1.731900098E-1", "1.818488474E-2"), ("2.095951857E-2", "2.625439472E-2"), ("1.125228406E-1", "1.073842352E1"))}
KEDENBURG = (("0.75831", "0.01007"), ("0.08495", "8.91377"))


def resonances(terms):
    """(B, C) to (B, sqrt C), the form of ``references``, with 60 digits."""
    return tuple((b, str(D(c).sqrt())) for b, c in terms)


def index(terms, wavelength_nm):
    L2 = (D(str(wavelength_nm)) / 1000) ** 2
    return (1 + sum(D(b) * L2 / (L2 - D(c)) for b, c in terms)).sqrt()


def parabola_at_20(wavelength_nm):
    """Index at 20 C from the parabola in temperature through the sets for 19, 21.5 and 24 C."""
    T, total = (D("19"), D("21.5"), D("24")), D(0)
    for t in T:
        part = index(DAIMON[float(t)], wavelength_nm)
        for s in T:
            if s != t:
                part *= (20 - s) / (t - s)
        total += part
    return total


def moments(shape, fwhm, delay):
    """Mean and variance of the power after a phase whose derivative is ``delay(W)``: <phi'> and <(A'/A)^2> + <phi'^2> - <phi'>^2 over the energy
    spectrum A^2, by composite Gauss-Legendre quadrature with 20000 nodes."""
    if shape == "gaussian":
        s2 = fwhm ** 2 / (4 * math.log(2))
        amp, slope, edge = (lambda w: np.exp(-s2 * w * w / 2)), (lambda w: -s2 * w), 14 / math.sqrt(s2)
    else:
        b = math.pi * fwhm / (4 * math.log(1 + math.sqrt(2)))
        amp, slope, edge = (lambda w: 1 / np.cosh(b * w)), (lambda w: -b * np.tanh(b * w)), 45 / b
    over = lambda f: main.integral(lambda w: amp(w) ** 2 * f(w), -edge, edge, 20000).real
    norm, mean = over(np.ones_like), over(delay)
    mean /= norm
    return mean, over(lambda w: slope(w) ** 2) / norm + over(lambda w: (delay(w) - mean) ** 2) / norm
