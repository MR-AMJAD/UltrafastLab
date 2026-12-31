# Changelog

## 0.1.1

* First public package release. Optical calculations are unchanged from 0.1.1rc4. Validation records and examples have been regenerated for 0.1.1.

## 0.1.1rc4 (candidate, not published)

* No change of any calculation. The recorded studies were run again with the same limits.
* New, opt-in: `validation/external/test_external_pulse.py` compares UP-05 and UP-13 with LASY and PyNLO. It runs only with `EXTERNAL_REFERENCE=1` and with those programs installed; they are not dependencies.

## 0.1.1rc3 (candidate, not published)

* Pulses, grids, coefficients and all earlier benchmarks are unchanged.
* The range of the index and the range of its derivatives are now shown separately: `Material.data()`, `Material.derivative_status()`, new entries in `dispersion()`, in the engines (`material_data`), in the
  demonstrations and on the interactive page. The entries name air or vacuum as the reference of the index.
* New check: *caution* when more than 1 % of the energy lies outside the range in which the derivatives are supported, also if the carrier lies inside.
* Water: the set for 20 C is an interpolation between measured temperatures; a third formula gives a GVD that is 11 to 21 % higher. Water stays provisional. Sapphire stays removed.
* The test of the derivatives is called what it is: arithmetic with the same coefficients.
* New: `python -m validation.scope`, positive and negative high orders against spectral quadrature, a short grid chosen by hand against the automatic one, and water against two other formulas.

## 0.1.1rc2 (candidate for the first publication)

* Packaging for PyPI. The calculations are those of 0.1.1rc1; the recorded benchmarks were run again with the same limits. The stored examples name the version that made them.

## 0.1.1rc1 (never published)

* README with the common structure of the family; installation takes `opticalagent-core` from PyPI. No program file changed.
* **Corrected: moments of strongly dispersed pulses.** The automatic time window could cut weak, far-travelling parts of the spectrum while the status stayed *ok*. For a 40 fs
  sech-squared pulse at 900 nm with a fourth order of 2e6 fs4 the **variance** was 1.32e-4 too small, which is 6.6e-5 in the **rms width**. The window now follows
  the energy of each spectral part times the second and third power of its delay, within a limit of samples.
* New checks: mean delay, rms width and skewness from the time samples against the same numbers from the spectrum, and the share of the variance at the ends of both windows.
  `moments()` returns a `status`, "converged" or "unresolved"; `summary()` has `rms_status`.
* New: `PulseField.spectral_moments()`, `refine()` for a repeat on finer and longer grids, `python -m validation.reliability`.
* **Corrected wording:** earlier documents called the relative error of the variance an error of the rms width.
* **Removed: sapphire** as a default material, because the source of its coefficients could not be verified. Enter your own formula with `Material`.
* Water is marked as provisional; pulses outside 450 to 800 nm get the status *caution*, because GVD is confirmed by a second formula only there.
* The extended benchmark was run again with the original limits. The earlier record with four missed rows is kept in `validation/history`.

## 0.1.1.dev1 (development version, not released)

No change of the calculations.

* New: extended benchmark with five further cases, `python -m validation.extended`, see [docs/VALIDATION_EXTENDED.md](docs/VALIDATION_EXTENDED.md).
* New: tutorial 2, [docs/TUTORIAL_2.md](docs/TUTORIAL_2.md).

## 0.1.0

First version, not released.

* Gaussian and sech-squared pulses: width, bandwidth, energy, average and peak power, spectra on wavelength and frequency axes
* Sampled complex pulses with numerical checks of time window, frequency window, sampling, wrap-around and material range
* Dispersion to fourth order and with the full index formula; fused silica, calcium fluoride, sapphire and water with sources
* Compensation with a specified spectral phase
* Relative two- and three-photon excitation with separate temporal and spatial factors; optional vectorial focus from ThreePhotonSim 0.9.1
* Six demonstrations, an interactive page and a benchmark of 14 cases
