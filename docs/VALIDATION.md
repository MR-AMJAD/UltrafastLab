# Validation

Run it with `python -m validation.run`. References are in `validation/references.py`, which does not import the package: direct quadrature instead of
FFT, 60-digit differences instead of closed derivatives, the wavelength form of GVD, the IAPWS formula for water, and published tables. The differences use the same coefficients as
the package, so they test arithmetic, not material data.
Limits are in `validation/limits.json`; `validation/results.json` holds every row of the recorded run and the SHA-256 of the limits.

**Recorded run:** 210 rows within the limits, 0 outside, 9 without a limit (information only).

**History.** The limits were written after development runs of single functions and before the first complete run, and were not changed afterwards. In the first complete run
one row of U14 failed: a time step of 20 fs was meant to be a bad setting, but the width was right within 0.03 % and the check said "caution", which is correct. The
example was replaced by a step of 40 fs, which really cuts the spectrum. Later a unit test showed that the automatically chosen window was slightly too small for very large third-order
phase (the check marked it). The window rule was widened and the whole benchmark was run again. For version 0.1.1rc1 the window rule was extended to weak, far-travelling parts of the
spectrum, sapphire left the default materials, and everything was run again with the same limits; that run is the recorded one.

| case | quantity | rows passed | largest error | limit |
|---|---|---|---|---|
| U01 Gaussian time-bandwidth product | time-bandwidth product | 1/1 | 2.2e-16 | 1e-09 |
| U01 Gaussian time-bandwidth product | peak power factor | 1/1 | 1.1e-16 | 1e-09 |
| U01 Gaussian time-bandwidth product | sampled time-bandwidth product | 3/3 | 1.4e-05 | 0.0001 |
| U02 Sech-squared time-bandwidth product | time-bandwidth product | 1/1 | 4.4e-16 | 1e-09 |
| U02 Sech-squared time-bandwidth product | peak power factor | 1/1 | 1.1e-16 | 1e-09 |
| U02 Sech-squared time-bandwidth product | sampled time-bandwidth product | 3/3 | 6.3e-05 | 0.0001 |
| U03 Gaussian broadening under pure GDD | width | 5/5 | 6.2e-07 | 1e-05 |
| U03 Gaussian broadening under pure GDD | power profile (absolute, input peak = 1) | 5/5 | 4.4e-16 | 1e-09 |
| U03 Gaussian broadening under pure GDD | chirp rate | 5/5 | 1.2e-14 | 1e-06 |
| U04 Symmetry of positive and negative GDD | power profile, opposite sign (absolute) | 2/2 | 2.8e-16 | 1e-12 |
| U05 Recovery with the opposite phase | envelope after equal and opposite phase (absolute) | 6/6 | 2.4e-16 | 1e-12 |
| U06 Parseval and spectral axes | energy in time against spectrum | 6/6 | 2.2e-16 | 1e-12 |
| U06 Parseval and spectral axes | energy on the wavelength axis | 6/6 | 2.1e-06 | 0.0001 |
| U07 Energy under pure phase | energy change | 3/3 | 2.2e-16 | 1e-12 |
| U07 Energy under pure phase | spectrum change | 3/3 | 2.2e-16 | 1e-12 |
| U08 Third-order asymmetry | mean delay | 4/4 | 1.1e-16 | 1e-09 |
| U08 Third-order asymmetry | variance | 4/4 | 4.4e-16 | 1e-09 |
| U08 Third-order asymmetry | third central moment | 4/4 | 6.7e-16 | 1e-08 |
| U08 Third-order asymmetry | power profile (absolute, input peak = 1) | 4/4 | 5.6e-16 | 1e-09 |
| U08 Third-order asymmetry | mirror image for opposite TOD (absolute) | 1/1 | 6.7e-16 | 1e-12 |
| U09 Convergence | width | 0/5 (not judged) | 5.4e-04 | no limit, information |
| U09 Convergence | power profile at 8 samples per FWHM (absolute) | 1/1 | 1.7e-16 | 1e-09 |
| U09 Convergence | width at the finest grid | 1/1 | 1.4e-08 | 1e-06 |
| U09 Convergence | observed order of the width | 1/1 | order 3.99 | at least 3 |
| U10 Material dispersion | derivatives against 60-digit differences | 36/36 | 2.7e-14 | 1e-10 |
| U10 Material dispersion | GVD in wavelength form | 9/9 | 2.5e-14 | 1e-10 |
| U10 Material dispersion | published GDD table (units of the last digit) | 15/15 | 5.0e-01 | 1 |
| U10 Material dispersion | published TOD table (units of the last digit) | 15/15 | 5.0e-01 | 1 |
| U10 Material dispersion | published GVD at 800 nm | 1/1 | 1.0e-03 | 0.002 |
| U10 Material dispersion | IAPWS check values (absolute) | 2/2 | 4.0e-07 | 1e-06 |
| U10 Material dispersion | water index (absolute) | 5/5 | 7.4e-05 | 0.0001 |
| U10 Material dispersion | water GVD at 800 nm | 1/1 | 2.9e-02 | 0.05 |
| U10 Material dispersion | water GVD near the end of the range | 0/1 (not judged) | 3.6e+00 | no limit, information |
| U10 Material dispersion | full index phase (absolute, rad) | 2/2 | 2.2e-11 | 1e-07 |
| U11 Relative excitation | shape factor | 4/4 | 4.4e-16 | 1e-09 |
| U11 Relative excitation | sampled shape factor | 4/4 | 2.2e-16 | 1e-09 |
| U11 Relative excitation | excitation after GDD | 6/6 | 4.4e-16 | 1e-09 |
| U11 Relative excitation | scaling with rate at fixed average power | 2/2 | 0.0e+00 | 1e-12 |
| U11 Relative excitation | factor product against direct integration | 2/2 | 2.5e-14 | 1e-06 |
| U12 Rejection of invalid input | rejected with | 23/23 | none accepted | stated error type |
| U13 Spatial factors and ThreePhotonSim | scalar volume factor | 4/4 | 2.6e-14 | 1e-09 |
| U13 Spatial factors and ThreePhotonSim | vectorial against scalar at low NA | 3/3 | 2.7e-04 | 0.005 |
| U13 Spatial factors and ThreePhotonSim | unit power through the focal plane | 1/1 | 2.3e-04 | 0.001 |
| U13 Spatial factors and ThreePhotonSim | node convergence of the vectorial volume | 0/3 (not judged) | 2.4e-05 | no limit, information |
| U14 Deliberately bad grids | bad setting | 2/2 | 0.57 (flagged unreliable) | must be flagged |
| U14 Deliberately bad grids | corrected setting | 2/2 | 2.1e-09 | 0.0001 |

## How independent is this?

* U01 to U09, U11 and U14 compare with mathematics. The same author wrote both sides, with different methods.
* Sapphire appears in U05 and U10 only as a user-supplied test crystal: a formula with unverified numbers that exercises the arithmetic. It is not a material of the package.
* U10: the test of the derivatives is **arithmetic verification with the same coefficients**. It is independent of the implementation, not of the coefficients, and says nothing about the material. The published tables were probably calculated from the same coefficients, so they confirm the copies and the
  derivatives, not the physics. Water is the only material compared with a separate formula. The two agree within 7.4e-5 in the index, but their GVD differs by 3 % at 800 nm and by 3.6 fs2/mm at 1030 nm. A third formula, compared in the
  [scope study](VALIDATION_EXTENDED.md#scope-study), differs more.
* U13 uses ThreePhotonSim as it is, without changes. The scalar formula is a second model, valid at low NA only. At high NA the volume factor was checked for convergence, not against another program.
* Nothing was compared with a measurement or with another pulse propagation program.
