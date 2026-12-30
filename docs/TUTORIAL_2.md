# Tutorial 2: a sampled pulse that can be trusted

The [first tutorial](TUTORIAL.md) shows what the package calculates. This one shows how to check the result and how to work back from a pulse to the glass. Every block continues the one
before it. All pulses are invented.

## 1. Against a formula

For a Gaussian pulse and pure group delay dispersion the width is known in closed form:

```python
from ultrafastlab import Pulse, PulseField, SpectralPhase, broadened_fwhm

p = Pulse("gaussian", 50, 900)
for gdd in (0, 1000, 5000):
    after = PulseField.from_pulse(p, phase=SpectralPhase(gdd_fs2=gdd))
    print(f"{gdd:5d} fs2: sampled {after.fwhm_fs:.3f} fs, formula {broadened_fwhm(50, gdd):.3f} fs, energy {after.energy_nj:.6f} nJ")
```

```text
    0 fs2: sampled 50.000 fs, formula 50.000 fs, energy 1.000000 nJ
 1000 fs2: sampled 74.665 fs, formula 74.665 fs, energy 1.000000 nJ
 5000 fs2: sampled 281.731 fs, formula 281.731 fs, energy 1.000000 nJ
```

## 2. The time window

A sampled pulse lives in a time window. Strong third- or fourth-order dispersion sends the weak wings of a sech-squared spectrum far away from the pulse. A window that cuts them hardly changes the
width at half maximum, but it changes the **variance** and its square root, the **rms width**. The status tells:

```python
from ultrafastlab import TimeGrid, suggest_grid

q = Pulse("sech2", 40, 900)
strong = SpectralPhase(fod_fs4=2e6)
long = PulseField.from_pulse(q, phase=strong)
short = PulseField.from_pulse(q, grid=TimeGrid(8192, 40 / 24), phase=strong)
for name, f in (("short", short), ("automatic", long)):
    m = f.moments()
    print(f"{name:9s} {f.grid.window_fs / 1e3:5.1f} ps, FWHM {f.fwhm_fs:.3f} fs, rms width {m['rms_fs']:.4f} fs, {m['status']}, status {f.status}")
a, b = short.moments()["rms_fs"], long.moments()["rms_fs"]
print(f"short window: variance {1 - (a / b) ** 2:.2e} too small, rms width {1 - a / b:.2e} too small")
print(f"rms width from the spectrum, short window: {short.spectral_moments()['rms_fs']:.4f} fs")
```

```text
short      13.7 ps, FWHM 64.369 fs, rms width 40.3072 fs, unresolved, status caution
automatic 218.5 ps, FWHM 64.369 fs, rms width 40.3099 fs, converged, status ok
short window: variance 1.32e-04 too small, rms width 6.62e-05 too small
rms width from the spectrum, short window: 40.3099 fs
```

The relative error of the variance is twice that of the rms width. The last line does not need the long window, because it uses the group delay of each spectral part; the comparison of both
ways is one of the checks behind the status. If the window would become too long, the status stays "unresolved". To test a result yourself, repeat it on other grids:

```python
from ultrafastlab import refine

for grid in (None, TimeGrid(8192, 40 / 24)):
    r = refine(q, strong, grid)
    print(r["status"], "; ".join(r["reasons"][:1]))
```

```text
converged 
unresolved used: temporal moments 6.6e-05, temporal skewness 0.0001, ends of the time window 0.00012
```

## 3. Third order makes a pulse lopsided

```python
for tod in (0, 40000, -40000):
    f = PulseField.from_pulse(Pulse("gaussian", 30, 900), phase=SpectralPhase(tod_fs3=tod))
    t, power = f.grid.t, f.power_w
    early, late = power[t < t[power.argmax()] - 60].sum(), power[t > t[power.argmax()] + 60].sum()
    print(f"TOD {tod:6d} fs3: {100 * early / power.sum():4.1f} % long before the peak, {100 * late / power.sum():4.1f} % long after it")
```

```text
TOD      0 fs3:  0.0 % long before the peak,  0.0 % long after it
TOD  40000 fs3:  1.0 % long before the peak, 11.6 % long after it
TOD -40000 fs3: 11.6 % long before the peak,  1.0 % long after it
```

Positive third-order dispersion puts the ripples behind the pulse, negative in front of it.

## 4. From a measured width to the dispersion

Two widths of a Gaussian pulse give the magnitude of the GDD, but not its sign. A piece of glass with known dispersion decides it:

```python
from ultrafastlab import Slab, gdd_from_broadening

true = SpectralPhase(gdd_fs2=-1800)
start = Pulse("gaussian", 45, 900)
seen = PulseField.from_pulse(start, phase=true).fwhm_fs
size = gdd_from_broadening(45, seen)
print(f"{seen:.1f} fs seen: GDD is +{size:.0f} or -{size:.0f} fs2")
glass = Slab("fused silica", 20)
with_glass = PulseField.from_pulse(start, phase=true).apply(glass).fwhm_fs
print(f"with {glass.coefficients(900).gdd_fs2:.0f} fs2 of glass the pulse becomes {'shorter: the sign is negative' if with_glass < seen else 'longer: the sign is positive'}")
```

```text
119.7 fs seen: GDD is +1800 or -1800 fs2
with 569 fs2 of glass the pulse becomes shorter: the sign is negative
```

This works for a clean Gaussian pulse with second-order dispersion only. A real pulse needs a measurement of its phase.

## 5. How much glass can a pulse stand?

```python
from ultrafastlab import Excitation, compare

print("fused silica at 900 nm, length that costs half of the excitation")
for fwhm in (100, 50, 25):
    p = Pulse("gaussian", fwhm, 900)
    row = []
    for order in (2, 3):
        lo, hi = 0.0, 2000.0
        for _ in range(30):
            mid = (lo + hi) / 2
            after = PulseField.from_pulse(p, phase=SpectralPhase(gdd_fs2=Slab("fused silica", 1).coefficients(900).gdd_fs2 * mid))
            left = compare(Excitation(p, 80), Excitation(after, 80), order, held=("pulse energy", "repetition rate"))["relative_excitation"]
            lo, hi = (mid, hi) if left > 0.5 else (lo, mid)
        row.append(f"order {order}: {lo:6.1f} mm")
    print(f"{fwhm:3d} fs  " + "   ".join(row))
```

```text
fused silica at 900 nm, length that costs half of the excitation
100 fs  order 2:  219.5 mm   order 3:  126.7 mm
 50 fs  order 2:   54.9 mm   order 3:   31.7 mm
 25 fs  order 2:   13.7 mm   order 3:    7.9 mm
```

Half the pulse duration allows a quarter of the glass. Only second-order dispersion is included here, so that the scaling is exact.
