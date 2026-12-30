# Extended validation

Recorded run of `python -m validation.extended validation/extended_results.json` with Python 3.12.4 and numpy 2.5.5, package 0.1.1rc4.

**33 of 33 limits met.** Comparison of calculations; nothing was measured. Package and benchmark have the same author.

References: `validation/extended_references.py`, closed forms that do not import the package. The limits in `validation/extended_limits.json` were written before the first
run of version 0.1.1.dev1 and are the same file here (SHA-256 `07eef3524d4ab443...`). W02 needs mpmath and is left out without it.

## The first result, and what was wrong

Version 0.1.1.dev1 met **29 of 33** limits. Four rows of W01 missed: sech-squared pulses with very strong fourth-order dispersion. The automatic time window left out parts of the spectrum below 1e-7
of its maximum. They are weak, but they travel far, and the status stayed *ok*. That record is kept unchanged in `validation/history`.

**Correction of the wording.** The page of that version, also kept there, speaks of an error of the *rms width* of up to 1.3e-4. The benchmark compares the **variance**. The error of the rms width, its square root, is half as large:

| 40 fs sech-squared pulse at 900 nm, fourth order 2e6 fs4 | variance | rms width |
|---|---|---|
| relative error in version 0.1.1.dev1 | 1.323e-4 | 6.62e-5 |
| relative error in this version | below 1e-14 | below 1e-14 |

The window rule and the checks were changed as described in [METHODS.md](METHODS.md#sampled-pulses). Two inputs of the benchmark had to be written differently, without a change of any case: the row "window 16 times
longer" names its grid as numbers, because the automatic grid is longer now, and sapphire is a user-supplied test crystal with unverified numbers, because the package no longer has it.

| case | quantity | version 0.1.1.dev1 | largest error | this version | largest error | limit |
|---|---|---|---|---|---|---|
| W01 | mean delay (relative to the rms width) | 9/11 **missed** | 3.7e-07 | 11/11 | 2.0e-15 | 1e-09 |
| W01 | variance | 9/11 **missed** | 1.3e-04 | 11/11 | 5.9e-15 | 1e-09 |
| W02 | profile against the Airy function (absolute, input peak = 1) | 3/3 | 8.8e-15 | 3/3 | 3.3e-16 | 1e-09 |
| W03 | excitation integral after third-order dispersion | 2/2 | 9.1e-14 | 2/2 | 9.1e-14 | 1e-09 |
| W04 | difference of group delays against integrated GDD | 4/4 | 8.7e-15 | 4/4 | 8.7e-15 | 1e-09 |
| W05 | one slab against ten slices (absolute, relative to the peak amplitude) | 1/1 | 2.5e-16 | 1/1 | 2.3e-16 | 1e-12 |
| W05 | order of two materials (absolute, relative to the peak amplitude) | 1/1 | 1.7e-16 | 1/1 | 1.7e-16 | 1e-12 |

## What the cases test

* **W01 Moments with mixed and fourth-order dispersion.** Mean delay and variance for ten mixtures of group delay, GDD, TOD and FOD and both pulse shapes. Fourth order was not covered before.
* **W02 Closed form with the Airy function.** The complete profile of a Gaussian pulse with GDD and TOD against the Airy function in 40-digit arithmetic.
* **W03 Excitation after third-order dispersion.** Second- and third-order excitation after pure TOD against quadrature.
* **W04 Group delay and GDD of materials.** The difference of the transit times of two colours must equal the integral of GDD between them. Two separate functions of the package are compared.
* **W05 Slices and order of elements.** Ten thin slices must act like one slab, and the order of two materials must not matter.

## Is a wrong rms width ever called converged?

`python -m validation.reliability` runs two pulse shapes, widths of 12 to 40 fs and nine kinds of dispersion on the automatic grid, on windows 4, 16 and 64 times shorter, and with an 8 times coarser step.
A result counts as wrong if its variance or mean delay is off by more than 1e-6 against the closed form. These are repeated calculations of a few cases on many grids, not independent scientific cases.

| 209 calculations | right | wrong |
|---|---|---|
| called converged | 61 | **0** |
| called unresolved | 15 | 133 |

2 further cases were refused, because they need more than 2^21 samples. The largest error of a variance called converged is 1.8e-08. On the automatic grid these cases stay unresolved:

| case | samples | error of the variance | error of the rms width | status |
|---|---|---|---|---|
| sech2, 20 fs, strong third order | 524288 | 3.4e-07 | 1.7e-07 | caution |
| sech2, 20 fs, strong fourth order | 2097152 | 1.4e-05 | 7.1e-06 | caution |
| sech2, 20 fs, strong mixed | 524288 | 2.2e-05 | 1.1e-05 | unreliable |
| sech2, 12 fs, strong third order | 2097152 | 1.5e-06 | 7.3e-07 | caution |
| sech2, 12 fs, fourth order | 1048576 | 1.5e-04 | 7.5e-05 | caution |
| sech2, 12 fs, negative fourth order | 1048576 | 1.5e-04 | 7.5e-05 | caution |
| sech2, 12 fs, mixed | 1048576 | 3.2e-05 | 1.6e-05 | caution |

The moments from the spectrum are right within 3e-14 for all grids with the fine step and a window of at least 20 input widths, also where the time samples are wrong.

**History.** The first run missed two limits, those for the moments from the spectrum. They had been stated for every window, but the method needs one that holds at least the undispersed pulse; shorter windows, down to 2.7 input widths, gave
errors up to 0.37, and all of them were called unresolved. The limits stayed the same and their scope was restricted to 20 input widths. After that the automatic window was made shorter where only the skewness had asked for more.
The first run is kept in `validation/history/reliability_first_run.json`.

## Scope study

Recorded run of `python -m validation.scope validation/scope_results.json`, package 0.1.1rc4. **126 of 126 limits met**; the limits were written before the first run
(SHA-256 `a58470822089b268...`). References: `validation/scope_references.py`, without the package and without a Fourier transform.

**Signs of high orders.** Gaussian and sech-squared pulses with GDD, third and fourth order of both signs, and a phase of fifth order given as samples, against quadrature over the spectrum. Variance and rms width are
separate rows, because the relative error of the width is half that of the variance.

| quantity on the automatic grid | rows | largest error | limit |
|---|---|---|---|
| mean delay (relative to the rms width) | 30 | 6.0e-14 | 1e-09 |
| variance | 30 | 1.3e-11 | 1e-09 |
| rms width | 30 | 6.7e-12 | 1e-09 |

**A grid chosen by hand.** The 40 fs sech-squared pulse at 900 nm of W01, step 40/24 fs. The short grid must be called unresolved, the automatic one converged.

| case | error of the variance | error of the rms width | moments | status of the field |
|---|---|---|---|---|
| FOD 2e+06, 8192 samples chosen by hand | 1.3e-04 | 6.6e-05 | unresolved | caution |
| FOD 2e+06, automatic | 1.1e-15 | 5.6e-16 | converged | ok |
| FOD -2e+06, 8192 samples chosen by hand | 1.3e-04 | 6.6e-05 | unresolved | caution |
| FOD -2e+06, automatic | 1.6e-15 | 6.7e-16 | converged | ok |

**Water, arithmetic.** The four derivatives of the complete formula against 60-digit differences of the same formula: 32 of 32, largest error 2e-14. Both sides use the same coefficients, so this
verifies arithmetic, also at wavelengths where the material data are not supported.

**Water, other formulas (no limit, information).** GVD in fs2/mm:

| wavelength | this package | IAPWS R9-97 | Kedenburg 2012 | derivatives |
|---|---|---|---|---|
| 450 nm | 71.35 | 71.52 | outside its range | inside the stated range of 450 to 800 nm |
| 500 nm | 60.67 | 60.78 | 67.23 | inside the stated range of 450 to 800 nm |
| 589 nm | 47.11 | 47.11 | 53.41 | inside the stated range of 450 to 800 nm |
| 700 nm | 34.68 | 34.44 | 40.44 | inside the stated range of 450 to 800 nm |
| 800 nm | 24.88 | 24.17 | 30.14 | inside the stated range of 450 to 800 nm |
| 850 nm | 19.94 | 18.87 | 24.94 | outside the stated range of 450 to 800 nm |
| 900 nm | 14.76 | 13.20 | 19.47 | outside the stated range of 450 to 800 nm |
| 950 nm | 9.18 | 6.99 | 13.57 | outside the stated range of 450 to 800 nm |
| 1000 nm | 3.05 | 0.03 | 7.04 | outside the stated range of 450 to 800 nm |
| 1030 nm | -0.97 | -4.60 | 2.74 | outside the stated range of 450 to 800 nm |
| 1064 nm | -5.89 | -10.32 | -2.56 | outside the stated range of 450 to 800 nm |
| 1100 nm | -11.59 | -17.03 | -8.75 | outside the stated range of 450 to 800 nm |

The set for 20 C agrees with the parabola in temperature through the sets for 19, 21.5 and 24 C within 6.5e-10 of the index. It is an interpolation, not a measurement at 20 C.
