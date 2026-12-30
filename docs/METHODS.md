# Scientific methods

## Conventions

| quantity | convention |
|---|---|
| real field | Re[a(t) exp(-i w0 t)]; a positive frequency offset W = w - w0 is a higher optical frequency |
| transform | A(W) = integral a(t) exp(+i W t) dt, a(t) = 1/(2 pi) integral A(W) exp(-i W t) dW |
| amplitude | \|a\|^2 is the cycle-averaged power in W; \|A\|^2 / (2 pi) is the energy per angular frequency |
| element | A is multiplied by exp(+i phi); the group delay is +d phi / dW |
| width | FWHM of the power ("intensity"), never of the amplitude |
| wavelength | always the vacuum wavelength |
| units | fs, nm, nJ, W, MHz, mW, mm for lengths of material; rad/fs for W; fs^2, fs^3, fs^4 |

Books that use exp(+i w t) have the opposite sign of i. GDD, TOD and their signs mean the same.

## Pulses

| | Gaussian | sech-squared |
|---|---|---|
| time-bandwidth product (FWHM x FWHM) | 2 ln 2 / pi = 0.4413 | (2 ln(1 + sqrt 2) / pi)^2 = 0.3148 |
| peak power x FWHM / energy | 2 sqrt(ln 2 / pi) = 0.9394 | ln(1 + sqrt 2) = 0.8814 |
| g2 = FWHM x integral P^2 / (integral P)^2 | 0.6643 | 0.5876 |
| g3 = FWHM^2 x integral P^3 / (integral P)^3 | 0.5095 | 0.4143 |

These four rows follow from elementary integrals and are checked by quadrature. Average power = energy x repetition rate.

**Bandwidth.** Two frequencies nu0 +- dnu/2 are separated in wavelength by c dnu / (nu0^2 - dnu^2/4). The common formula lambda^2 dnu / c leaves out the last
term; `bandwidth_nm(..., exact=False)` gives it. **Spectral density.** The energy in an interval must not depend on the axis, so
S_lambda = S_w 2 pi c / lambda^2. The factor (Jacobian) moves the maximum of a broad spectrum to shorter wavelengths. The FWHM of S_lambda therefore differs slightly from the converted frequency width.

## Dispersion

A length L of material adds phi(W) = L [beta(w0 + W) - beta(w0) - beta'(w0) W] with beta = n w / c. The two subtracted terms are the absolute phase and the
transit time: pulses are described in the frame that moves with the group velocity. GDD, TOD and FOD are L times the second, third and fourth
derivative of beta. They are calculated from the Sellmeier formula in closed form, written as partial fractions in the frequency, so no
numerical differentiation takes place. By default the full phase is applied, not the Taylor series.

Pure GDD D stretches a Gaussian pulse of width t to t sqrt(1 + (4 ln 2 D / t^2)^2). `broadened_fwhm` gives this formula; sech-squared pulses and third order need the sampled pulse.

**Third order.** For a Gaussian pulse, with v the variance of W and a = TOD / 2, the power profile has the mean a v, the variance t0^2 + 2 a^2 v^2
and the third central moment 8 a^3 v^3 - a / 2. A small positive TOD therefore gives a negative skewness although the pulse is delayed; a large one
gives a positive skewness and a trailing oscillation.

**Compensation** is a specified polynomial phase. The package does not model a grating or prism compressor or a chirped mirror.

## Material data

Sources, range and temperature of each entry are in `src/ultrafastlab/data/materials.json`. A request outside the range raises `RangeError`. A pulse with more than one
part in a million of its energy outside the range is refused; a smaller share is reported by a check and keeps the phase of the nearest valid frequency.
Temperature is not a variable. The formulas of fused silica and calcium fluoride give the index relative to air, that of water relative to vacuum. This is not corrected; it changes the index by about 0.0003.

**Two ranges.** The range of the index says where the formula was fitted. It does not say that its derivatives are right: a fit that is good to 1e-5 in the index can be wrong by more than 100 % in GVD.
Water therefore carries a narrower range for its derivatives, 450 to 800 nm, where a second formula agrees with GVD within 3 %. A carrier outside it, or more than 1 % of the energy outside it, gives the
status *caution*. For the glasses no separate range is stated, because no second formula was compared. `Material.data()` returns both ranges, the reference of the index (air or vacuum), temperature and
source; `dispersion()` and the engines carry the same information.

`UserMaterial` holds coefficients that you enter for one wavelength, `Material` a Sellmeier formula of your own. Both are labelled "not verified".

## Sampled pulses

`suggest_grid` chooses the step from the pulse width and the window from the group delays across the spectrum. The window holds

1. every spectral part above 1e-7 of the maximum, and
2. weaker parts as long as energy x delay^2 (delay^3) adds more than 1e-11 (1e-8) to the second (third) moment. This rule stops at 2^19 samples; no grid exceeds 2^21.

The second rule matters for sech-squared pulses: their spectrum falls only exponentially, while the delay grows with the second or third power of the frequency offset. Every pulse carries these checks:

| check | caution | unreliable |
|---|---|---|
| energy near the ends of the time window | 1e-8 | 1e-4 |
| energy near the ends of the frequency window | 1e-8 | 1e-4 |
| time step / FWHM | 1/8 | 1/4 |
| largest group delay / half window (wrap-around) | 0.8 | 0.95 |
| rms width and mean delay: time samples against spectrum, relative to the rms width | 1e-7 | 1e-3 |
| skewness: time samples against spectrum | 1e-5 | 1e-2 |
| share of the variance near the ends of the time window | 1e-7 | 1e-3 |
| share of the variance from the ends of the frequency window and from frequencies at or below zero | 1e-7 | 1e-3 |
| carrier outside the supported dispersion range of a material | any | never |
| energy at or below zero frequency | 1e-12 | 1e-6 |
| energy outside the material range | 1e-9 | 1e-6 (refused) |

"Unreliable" gives a `SamplingWarning`, or a `SamplingError` with `strict=True`, and figures carry the words in the title. FWHM is the distance of the outermost
half-maximum points. With satellites above one half it spans all of them; then use the standard deviation or the peak power.

**Variance and rms width.** `rms_fs` is the standard deviation of the power profile, the square root of the variance. A small relative error e of the variance is an error e / 2 of the rms width.

**Moments from the spectrum.** With A = B exp(i phi) the time operator is t A = (phi' B - i dB/dW) exp(i phi). Mean, variance and skewness follow from sums over W with the group delay phi' in closed
form and dB/dW from the undispersed pulse. A dispersed tail that wraps around in time does not falsify them, so they reveal it in the time samples. They need a time window of at least about 20
input widths and a frequency window that holds the spectrum. `spectral_moments` returns them; `moments` uses the time samples and says "converged" only if all four checks of the moments are ok.

`refine(pulse, phase)` repeats a calculation with twice the window, half the step and both, and returns "converged" or "unresolved" with the reasons.

## Relative excitation

If the shape of the focus does not change during the pulse, the irradiance is P(t) h(r), with h the irradiance per unit power. The time-averaged
excitation of order n is proportional to

    f x U^n x C_n x G_n,   C_n = integral P^n dt / (integral P dt)^n,   G_n = integral h^n dV

f is the repetition rate and U the pulse energy. C_n holds all temporal effects, G_n all spatial effects, and the energy appears once. For n = 3, C_3 is the
integral of the cubed power. `compare` returns the ratio of two cases, each factor separately, and needs to know what is held fixed:

| change at transform-limited shape | order 2 | order 3 |
|---|---|---|
| width x 2, same energy and rate | 1/2 | 1/4 |
| rate / 2, same average power | 2 | 4 |
| energy / 2, same rate | 1/4 | 1/8 |

`compare` checks the stated condition and accepts only `SpatialFactor` objects for the focus. A peak power or a peak irradiance cannot be passed in, because it would count a factor twice.

**Two focus models that are never mixed.** `scalar_gaussian` is the paraxial Gaussian beam in closed form. `vectorial` uses the Richards-Wolf field of
ThreePhotonSim, with polarisation, pupil fill and aberration. Its field is normalised to unit power in front of the pupil, so losses at the pupil edge
are part of G_n. h is n |E|^2 / 2. Both agree at low NA (see VALIDATION.md).

**When the separation fails.** The focus is calculated at the centre wavelength. `wavelength_spread` tells how much G_n changes at the half-maximum wavelengths. Chromatic focal shift, pulse-front curvature and different delays across the pupil are not included.
