# Extended validation

Recorded run of `python -m validation.extended validation/extended_results.json` with Python 3.12.4 and numpy 2.5.5, package 0.1.1.dev1.

**29 of 33 limits met.** Comparison of calculations; nothing was measured. Package and benchmark have the same author.

References: `validation/extended_references.py`, closed forms that do not import the package. The limits in `validation/extended_limits.json` were written before the first
run and not changed. W02 needs mpmath and is left out without it.

**Four rows of W01 miss their limit and are kept.** They belong to sech-squared pulses with very strong fourth-order dispersion. The automatic time window leaves out parts
of the spectrum below 1e-7 of its maximum. These parts travel far, so the rms width is up to 1.3e-4 too small although the status is *ok*. With a window 16 times longer the
same calculation agrees to 1e-13 or better (two rows that were added after the first run), so the formula is right and the window is the reason. FWHM, peak power and excitation are hardly affected. If you
need rms widths with strong fourth order, give a longer `TimeGrid`.

| case | quantity | rows met | largest error | limit |
|---|---|---|---|---|
| W01 Moments with mixed and fourth-order dispersion | mean delay (relative to the rms width) | 9/11 **missed** | 3.7e-07 | 1e-09 |
| W01 Moments with mixed and fourth-order dispersion | variance | 9/11 **missed** | 1.3e-04 | 1e-09 |
| W02 Closed form with the Airy function | profile against the Airy function (absolute, input peak = 1) | 3/3 | 8.8e-15 | 1e-09 |
| W03 Excitation after third-order dispersion | excitation integral after third-order dispersion | 2/2 | 9.1e-14 | 1e-09 |
| W04 Group delay and GDD of materials | difference of group delays against integrated GDD | 4/4 | 8.7e-15 | 1e-09 |
| W05 Slices and order of elements | one slab against ten slices (absolute, relative to the peak amplitude) | 1/1 | 2.5e-16 | 1e-12 |
| W05 Slices and order of elements | order of two materials (absolute, relative to the peak amplitude) | 1/1 | 1.7e-16 | 1e-12 |

## What the cases test

* **W01 Moments with mixed and fourth-order dispersion.** Mean delay and variance for ten mixtures of group delay, GDD, TOD and FOD and both pulse shapes. Fourth order was not covered before.
* **W02 Closed form with the Airy function.** The complete profile of a Gaussian pulse with GDD and TOD against the Airy function in 40-digit arithmetic.
* **W03 Excitation after third-order dispersion.** Second- and third-order excitation after pure TOD against quadrature.
* **W04 Group delay and GDD of materials.** The difference of the transit times of two colours must equal the integral of GDD between them. Two separate functions of the package are compared.
* **W05 Slices and order of elements.** Ten thin slices must act like one slab, and the order of two materials must not matter.
