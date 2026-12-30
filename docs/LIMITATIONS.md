# Known limitations

* **Simulation only.** No result was compared with a measured pulse. Ratios say nothing about fluorescence yield, detection or suitable exposure of a sample.
* **Linear and passive.** No self-phase modulation, gain, absorption, scattering or reflection loss. Intense pulses in glass can break this assumption without a warning.
* **One spatial mode.** No spatial chirp, pulse-front tilt or focus-dependent delay. Material lengths are single passes at normal incidence.
* **Envelope description.** Pulses shorter than about three optical cycles are at the edge of the model, although the checks may still pass.
* **Materials.** Fused silica, calcium fluoride, and water at one temperature each. Sapphire, common optical glasses such as BK7 and SF10, and air are listed as pending and are refused.
* **The original papers of the coefficients were not read;** the numbers were compared between published copies. Sapphire was removed, because neither of its two sources could be examined.
* **Water is provisional.** Its index is known from 182 to 1129 nm, its dispersion much less well. The set of coefficients is listed for 20 C, but the abstract of the paper names measurements at 19, 21.5
  and 24 C. The listed set equals the parabola in temperature through the other three within 7e-10, so it was derived by interpolation and not measured at 20 C.
* **GVD of water depends strongly on the fit.** Three published formulas, in fs2/mm (used here / IAPWS R9-97 / Kedenburg 2012): 60.7 / 60.8 / 67.2 at 500 nm, 24.9 / 24.2 / 30.1 at 800 nm, 14.8 / 13.2 / 19.5 at
  900 nm, -1.0 / -4.6 / +2.7 at 1030 nm. Near 1030 nm not even the sign is established. IAPWS states an index uncertainty of 1.5e-5 below 700 nm but 1e-3 above, and says nothing about derivatives, so it is
  weak evidence there. Outside 450 to 800 nm the status is *caution*. From 450 to 800 nm "supported" means agreement within 3 % with one of the two other formulas; the third is 11 to 21 % higher.
* **Indices of fused silica and calcium fluoride are relative to air,** that of water to vacuum. This is not converted. With the index of air included, their GVD would be about
  0.04 fs2/mm higher at 800 nm and 0.02 fs2/mm higher at 1300 nm. That is small, except close to the zero of GVD.
* **Dispersion near the zero of GVD** is sensitive to temperature and glass type. The sign of GVD of fused silica changes near 1270 nm.
* **Air is not modelled.** Metres of air matter for pulses of a few tens of femtoseconds.
* **Compensation** is an ideal phase. Real compressors add third order and losses.
* **Vectorial focus:** ideal aplanatic objective, homogeneous medium, one wavelength. The volume ends at 20 axial scale lengths; for order 2 about 3 percent of the unlimited integral lies outside.
* **Rms width, mean delay and skewness** depend on very weak parts of the pulse. With strong third or fourth order and short sech-squared pulses the window they need exceeds the sample limit.
  The result is then marked "unresolved", with status *caution* or *unreliable*, although FWHM and peak power can be right. The ideal wings of a sech-squared spectrum are also a model; a real spectrum ends earlier.
* **Fields made from your own samples** can only be checked against themselves. What was cut off before is not noticed.
* **FWHM hides satellites.** Prefer the peak power or the excitation ratio for pulses with third order.
* Tested on Windows 11 with Python 3.12 and 3.13 only. The workflow for other systems was not run yet.
