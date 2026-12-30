# Getting started

All pulses here are invented. Every block runs as shown and prints the text below it.

## 1. A pulse

Numbers are in fs, nm and nJ. Text with a unit is converted, and a wrong unit is refused.

```python
from ultrafastlab import Pulse

p = Pulse("sech2", "0.1 ps", "1.03 um", energy_nj=5)
print(f"{p.bandwidth_nm:.2f} nm, {p.peak_power_w / 1e3:.1f} kW peak, {p.average_power_mw('40 MHz'):.0f} mW average")
```

```text
11.14 nm, 44.1 kW peak, 200 mW average
```

## 2. Glass in the way

```python
from ultrafastlab import Pulse, PulseField, Slab, Stack, compensation

p = Pulse("gaussian", 40, 1030)
path = Stack(Slab("fused silica", 50), Slab("calcium fluoride", 10))
c = path.coefficients(1030)
print(f"GDD {c.gdd_fs2:.0f} fs2, TOD {c.tod_fs3:.0f} fs3")
after = PulseField.from_pulse(p, phase=path)
print(f"{p.fwhm_fs:g} fs becomes {after.fwhm_fs:.1f} fs, numerical status {after.status}")
for orders in ((2,), (2, 3)):
    fixed = after.apply(compensation(path, 1030, orders))
    print(f"orders {orders} compensated: {fixed.fwhm_fs:.2f} fs, peak {fixed.peak_power_w / p.peak_power_w:.3f} of the shortest pulse")
```

```text
GDD 1134 fs2, TOD 2261 fs3
40 fs becomes 88.0 fs, numerical status ok
orders (2,) compensated: 40.22 fs, peak 0.996 of the shortest pulse
orders (2, 3) compensated: 40.00 fs, peak 1.000 of the shortest pulse
```

## 3. Data that are missing

The package does not extrapolate and does not guess coefficients.

```python
from ultrafastlab import RangeError, PendingDataError, Slab, UserMaterial, material

for name, nm in (("water", 1300), ("sapphire", 800)):
    try:
        material(name).dispersion(nm)
    except (RangeError, PendingDataError) as e:
        print(f"{type(e).__name__}: {str(e)[:60]}...")
own = UserMaterial("my glass", 800, gvd_fs2_per_mm="1000 fs2/cm", tod_fs3_per_mm=50)
print(own.status, Slab(own, 10).coefficients(800).gdd_fs2)
```

```text
RangeError: water: 1300 nm requested, data valid from 182 to 1129 nm...
PendingDataError: sapphire: reference data pending (removed from the default m...
user-defined, not verified 1000.0
```

## 4. What broadening costs

State what is held fixed. The function checks it.

```python
from ultrafastlab import Excitation, Pulse, PulseField, Slab, compare

p = Pulse("gaussian", 40, 800)
after = PulseField.from_pulse(p, phase=Slab("fused silica", 25))
for n in (2, 3):
    r = compare(Excitation(p, 80), Excitation(after, 80), n, held=("pulse energy", "repetition rate"))
    print(f"order {n}: {r['relative_excitation']:.3f} of the undispersed value")
slow = compare(Excitation(p.with_average_power(20, 80), 80), Excitation(p.with_average_power(20, 1), 1), 3, held="average power")
print(f"1 instead of 80 MHz at equal average power, order 3: {slow['relative_excitation']:.0f} times")
```

```text
order 2: 0.538 of the undispersed value
order 3: 0.290 of the undispersed value
1 instead of 80 MHz at equal average power, order 3: 6400 times
```

## 5. Adding the focus

This needs ThreePhotonSim 0.9.1. The spatial factors come from the vectorial field, the temporal factor from the pulse.

```python
from ultrafastlab import Excitation, Pulse, PulseField, Slab, compare, focal

p = Pulse("gaussian", 40, 1300)
after = PulseField.from_pulse(p, phase=Slab("calcium fluoride", 80))
half, full = (focal.vectorial(0.8, 1300, 3, pupil_fill=f) for f in (0.5, 0.8))
r = compare(Excitation(p, 1), Excitation(after, 1), 3, held="pulse energy", spatial=(half, full))
print(f"time {r['temporal_factor']:.3f} x space {r['spatial_factor']:.3f} = {r['relative_excitation']:.3f}")
```

```text
time 0.388 x space 1.709 = 0.662
```
