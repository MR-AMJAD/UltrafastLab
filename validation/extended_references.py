"""Closed forms for the extended benchmark.  Nothing here imports the package.  Times in fs, frequencies in rad/fs."""
import math


def spectral_moments(shape, fwhm):
    """(variance of the input power, <W^2>, <W^4>, <W^6>) of the transform-limited pulse."""
    if shape == "gaussian":
        s2 = fwhm ** 2 / (8 * math.log(2))
        v = 1 / (4 * s2)
        return s2, v, 3 * v ** 2, 15 * v ** 3
    T = fwhm / (2 * math.log(1 + math.sqrt(2)))                 # sech^2(t / T); its spectrum is a logistic distribution
    return math.pi ** 2 * T ** 2 / 12, 1 / (3 * T ** 2), 7 / (15 * T ** 4), 31 / (21 * T ** 6)


def delay_and_variance(shape, fwhm, gdd, tod, fod, gd=0.0):
    """Mean and variance of the power profile after the phase: <phi'> and var(t) + var(phi'), exact for a real, even input spectrum."""
    s2, m2, m4, m6 = spectral_moments(shape, fwhm)
    mean = gd + tod * m2 / 2
    square = gd ** 2 + gdd ** 2 * m2 + tod ** 2 * m4 / 4 + fod ** 2 * m6 / 36 + gd * tod * m2 + gdd * fod * m4 / 3
    return mean, s2 + square - mean ** 2


def airy_profile(fwhm, gdd, tod, t):
    """Power of a Gaussian pulse (input peak = 1) after GDD and TOD in closed form with the Airy function, 40 digits (mpmath)."""
    import mpmath as mp
    mp.mp.dps = 40
    s = mp.mpf(fwhm) ** 2 / (8 * mp.log(2))                     # spectrum exp(-s W^2)
    a = mp.mpf(tod) / 6                                         # integral exp(-(s - i gdd/2) W^2 + i a W^3 - i W t) dW
    c = mp.cbrt(3 * abs(a))
    sign = 1 if a > 0 else -1
    b = mp.mpc(s, -mp.mpf(gdd) / 2)
    out = []
    for x in t:
        # W = sign * u / c - shift removes the square; standard form 2 pi Ai(z) = integral exp(i u^3 / 3 + i z u) du
        beta = b / c ** 2                                       # exponent: i u^3/3 - beta u^2 - i sign x u / c
        z = -sign * mp.mpf(float(x)) / c + beta ** 2
        const = mp.exp(2 * beta ** 3 / 3 - sign * mp.mpf(float(x)) / c * beta)
        u = 2 * mp.pi / c * mp.airyai(z) * const
        out.append(float(abs(u) ** 2 * s / mp.pi))              # input: integral exp(-s W^2) dW = sqrt(pi / s)
    return out
