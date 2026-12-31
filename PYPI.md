# UltrafastLab

**Predict what glass does to a femtosecond pulse, and what that costs in two- and three-photon excitation.**

Version 0.1.1 · MIT licence · Python 3.10 or newer · simulation only, no measured data

![A 30 fs pulse spreads in fused silica, and the two- and three-photon excitation that is left](https://raw.githubusercontent.com/MR-AMJAD/UltrafastLab/main/docs/images/hero.png)

*Calculated with this package. After 20 mm of fused silica a 30 fs pulse at 800 nm is 73 fs long, and 17 % of the three-photon excitation is left at equal pulse energy.*

* **Pulses:** Gaussian and sech-squared, with bandwidth, energy, peak and average power, and spectra on wavelength and frequency axes
* **Dispersion:** group delay, GDD, third and fourth order, or the full index formula, for three materials with named sources
* **Compensation** with a specified spectral phase
* **Relative excitation** of second and third order, with time and space kept apart; optional vectorial focus from ThreePhotonSim
* **Numerical checks** on every sampled pulse. A bad grid is reported, not plotted silently

## Engineering problem

Every lens, window and objective stretches a femtosecond pulse. In two- and three-photon microscopy the signal follows the second or third power of the peak, so
a pulse that is twice as long gives half or a quarter of the signal at the same pulse energy. This package answers:

* How long is the pulse behind this glass, and which order of dispersion decides?
* How much is recovered by compensating GDD alone?
* How much relative excitation is left, with pulse energy, average power or repetition rate held fixed?

## Installation

Python 3.10 or newer, in a virtual environment:

```
python -m pip install "ultrafastlab[excitation,figures]"
python -m ultrafastlab demo --out demo_report
```

pip fetches numpy, the shared package `opticalagent-core`, ThreePhotonSim (extra `excitation`, for the vectorial focus) and matplotlib (extra `figures`) from PyPI. The
last command writes `demo_report/REPORT.html` and the interactive page `demo_report/explorer.html`. Without the two extras it leaves out the vectorial demonstration
and the PNG files.

## Example

```python
from ultrafastlab import Excitation, Pulse, PulseField, Slab, compare, compensation

pulse, glass = Pulse("gaussian", 30, 800), Slab("fused silica", 20)
after = PulseField.from_pulse(pulse, phase=glass)
fixed = after.apply(compensation(glass, 800, orders=(2,)))
print(f"GDD {glass.coefficients(800).gdd_fs2:.0f} fs2: {pulse.fwhm_fs:g} fs -> {after.fwhm_fs:.1f} fs -> {fixed.fwhm_fs:.1f} fs after compensation")
for order in (2, 3):
    r = compare(Excitation(pulse, 80), Excitation(after, 80), order, held="pulse energy")
    print(f"order {order}: {r['relative_excitation']:.2f} of the excitation is left")
```

```text
GDD 723 fs2: 30 fs -> 73.2 fs -> 30.1 fs after compensation
order 2: 0.41 of the excitation is left
order 3: 0.17 of the excitation is left
```

The [tutorial](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/TUTORIAL.md) goes on from here, and [tutorial 2](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/TUTORIAL_2.md) shows how to check a sampled pulse.

## Second and third order

![A 20 fs pulse at 1300 nm after 100 mm of fused silica, and after compensation](https://raw.githubusercontent.com/MR-AMJAD/UltrafastLab/main/docs/images/third_order.png)

*At 1300 nm fused silica has almost no GVD, so the third order decides. Compensating GDD alone leaves the oscillating tail.*

## Interactive page

![The interactive page with intensity, spectrum, spectral phase, pulse width and relative excitation](https://raw.githubusercontent.com/MR-AMJAD/UltrafastLab/main/docs/images/explorer.png)

*Three examples at 800, 1030 and 1300 nm. The page shows curves calculated by the package and works offline.*

## Materials

The tabulated ranges for fused silica and calcium fluoride apply to the refractive index. Separate accuracy ranges for derivatives have not been established. Check dispersion against independent data at your working wavelength, especially near the limits of a formula.

| material | valid range | source |
|---|---|---|
| fused silica | 210 to 3710 nm | Malitson 1965 |
| calcium fluoride | 230 to 9700 nm | Malitson 1963 |
| water, provisional | index 182 to 1129 nm, its derivatives only 450 to 800 nm | Daimon and Masumura 2007 |

The coefficients were compared between published copies; the original papers were not read. Requests outside the range are refused. The index is relative to air for the two glasses and to vacuum for water. Sapphire, BK7, SF10 and air are listed as pending. You can enter
your own coefficients, which stay labelled as not verified. See [REFERENCES.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/REFERENCES.md).

## Command line

```
python -m ultrafastlab engines
python -m ultrafastlab run pulse --set fwhm_fs=50 wavelength_nm=1030 shape=sech2
python -m ultrafastlab run dispersion --json inputs.json
python -m ultrafastlab examples --out example_runs
```

For the dispersion run, `inputs.json` holds for example `{"fwhm_fs": 50, "wavelength_nm": 1030, "materials": [["fused silica", 30]]}`.
`examples` writes result folders with inputs, outputs and SHA-256 hashes, which `verify` can check and recalculate.

## Scientific methods

A length $L$ of material with index $n$ adds the spectral phase

$$
\phi(\Omega) = L \left[ \beta(\omega_0 + \Omega) - \beta(\omega_0) - \beta'(\omega_0)\, \Omega \right], \qquad \beta = n \omega / c ,
$$

and GDD, TOD and fourth order are $L$ times the derivatives of $\beta$, in closed form from the index formula. The time-averaged excitation of order $n$ is proportional to
$f U^n C_n G_n$ with the repetition rate $f$ and the pulse energy $U$:

$$
C_n = \frac{\int P^n dt}{\left( \int P\, dt \right)^n}, \qquad G_n = \int h^n dV .
$$

$C_n$ holds all effects of the pulse shape $P(t)$ and $G_n$ all effects of the focus $h$, so nothing is counted twice. Definitions and conventions: [docs/METHODS.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/METHODS.md).

## Validation evidence

A benchmark of 14 cases compares the package with closed forms, direct quadrature, 60-digit arithmetic and published tables. The limits were fixed before the recorded run.

| check | largest error |
|---|---|
| time-bandwidth product against direct Fourier integrals | below 1e-9 relative |
| broadened width of a Gaussian pulse after pure GDD | 6e-7 relative |
| pulse after equal and opposite phase | below 1e-15 of the peak amplitude |
| dispersion coefficients against 60-digit differences of the same formula (arithmetic only) | 3e-14 relative |
| published GDD and TOD tables for three materials, 400 to 2000 nm | agree within their two printed digits |
| temporal times spatial factor against direct integration over time and volume | 3e-14 relative |
| vectorial against scalar focus at NA 0.1 | 3e-4 relative |

These are checks against theory and other calculations. There is no comparison with a measured pulse. All rows, and what failed first, are in [VALIDATION.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/VALIDATION.md).
Five more cases, a correction of the time window that they led to, and a test whether a wrong rms width is ever called converged: [VALIDATION_EXTENDED.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/VALIDATION_EXTENDED.md).

## Numerical limitations

* Linear, passive, one spatial mode: no self-phase modulation, absorption, pulse-front tilt or chromatic focal shift.
* Excitation is a ratio of two cases. It does not predict fluorescence and gives no advice on exposure.
* Compensation is an ideal phase, not a model of a compressor.
* Rms widths after very strong third or fourth order can stay unresolved; the status says so.
* Water data are provisional. Three published formulas give a GVD of 24 to 30 fs²/mm at 800 nm and do not agree about its sign near 1030 nm. Sapphire and air are not included.

The full list is in [LIMITATIONS.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/LIMITATIONS.md), the formulas and conventions are in [METHODS.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/docs/METHODS.md).

## Reproducibility

With the package installed, from this folder:

```
python -m unittest discover -s tests
python -m validation.run
python -m validation.scope
```

Comparison with other programs is opt-in. It needs pytest and LASY and PyNLO, which are not dependencies of this package:

```powershell
$env:EXTERNAL_REFERENCE = "1"; python -m pytest -rs validation/external
```

The first command also runs the Python examples of this page and compares their output with the text shown. The other two repeat the benchmark and the scope study with their stored limits.
The figures come from `python docs/figures/readme_figures.py`.

## Dependencies

| package | needed for |
|---|---|
| numpy 1.24 or newer | all calculations |
| opticalagent-core 0.9 | units, run records, reports, shared optics |
| threephotonsim 0.9.1 or newer 0.9.x (extra `excitation`) | vectorial focus |
| matplotlib 3.7 or newer (extra `figures`) | PNG files |

Versions and licences: [DEPENDENCIES.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/DEPENDENCIES.md).

## Status

Windows is the supported platform. The test matrix covers Python 3.10–3.13 on Windows, Ubuntu and macOS. The API may change before 1.0.

## The seven repositories

Each repository can be used alone.

| repository | what it does | installation |
|---|---|---|
| [OpticalAgent](https://github.com/MR-AMJAD/OpticalAgent) | the application: requirement, selection, diagnosis, correction, verification, report | PyPI, with the next three |
| [WavefrontLab](https://github.com/MR-AMJAD/WavefrontLab) | aberrations, sensorless adaptive optics, modulator calibration | PyPI |
| [ThreePhotonSim](https://github.com/MR-AMJAD/ThreePhotonSim) | vectorial focusing and multiphoton excitation | PyPI |
| [OptoMechanicalDesigner](https://github.com/MR-AMJAD/OptoMechanicalDesigner) | lens mounts, clearances, CAD export, tolerance yield | PyPI |
| [ImagingMetrologyLab](https://github.com/MR-AMJAD/ImagingMetrologyLab) | point spread function, MTF, beam profile and camera noise from images | PyPI |
| [BeamPropagationLab](https://github.com/MR-AMJAD/BeamPropagationLab) | Gaussian beams and sampled scalar propagation with numerical checks | PyPI |
| [UltrafastLab](https://github.com/MR-AMJAD/UltrafastLab) | femtosecond pulses, dispersion and relative multiphoton excitation | PyPI |

## Citation

If UltrafastLab helps your work, please cite it with the data in [CITATION.cff](https://github.com/MR-AMJAD/UltrafastLab/blob/main/CITATION.cff); GitHub offers them under *Cite this repository*.
State the version, because results can change between versions.

## References

* I. H. Malitson, J. Opt. Soc. Am. 55, 1205 (1965). [doi:10.1364/JOSA.55.001205](https://doi.org/10.1364/JOSA.55.001205)
* A. M. Weiner, *Ultrafast Optics* (Wiley, 2009). [doi:10.1002/9780470473467](https://doi.org/10.1002/9780470473467)
* C. Xu and W. W. Webb, J. Opt. Soc. Am. B 13, 481 (1996). [doi:10.1364/JOSAB.13.000481](https://doi.org/10.1364/JOSAB.13.000481)

The full list, with what was read and what could not be verified, is in [REFERENCES.md](https://github.com/MR-AMJAD/UltrafastLab/blob/main/REFERENCES.md).

## Licence

MIT. See [LICENSE](https://github.com/MR-AMJAD/UltrafastLab/blob/main/LICENSE).
