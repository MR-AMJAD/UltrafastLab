"""Figures of the README, calculated with the installed package.  Needs matplotlib.   python docs/figures/readme_figures.py"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import style  # noqa: E402
from ultrafastlab import Excitation, Pulse, PulseField, Slab, SpectralPhase, compare, compensation, suggest_grid  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "images"
ACCENT = style.SERIES[1]
HELD = ("pulse energy", "average power", "repetition rate")


def hero():
    p, L = Pulse("gaussian", 30, 800), np.linspace(0, 30, 121)
    g = suggest_grid(p, Slab("fused silica", 30))
    f0, ref = PulseField.from_pulse(p, g), Excitation(p, 1)
    fs = [f0.apply(Slab("fused silica", v), strict=True) for v in L]
    t = np.linspace(-120, 120, 481)
    fig = style.figure(3.9, "A 30 fs pulse spreads in glass", "800 nm, fused silica, calculated with UltrafastLab", ACCENT)
    a = fig.add_axes((0.07, 0.15, 0.40, 0.58))
    im = a.pcolormesh(L, t, np.array([np.interp(t, g.t, f.power_w) for f in fs]).T / p.peak_power_w, cmap=style.glow(ACCENT), vmin=0, vmax=1, shading="gouraud", rasterized=True)
    a.set(xlabel="glass (mm)", ylabel="time (fs)", title="Power, relative to the input peak")
    fig.colorbar(im, ax=a, pad=0.02)
    b = fig.add_axes((0.58, 0.15, 0.39, 0.58))
    for n, c in ((2, style.SERIES[0]), (3, style.SERIES[1])):
        b.plot(L, [compare(ref, Excitation(f, 1), n, HELD)["relative_excitation"] for f in fs], color=c, label={2: "two-photon", 3: "three-photon"}[n])
    b.set(xlabel="glass (mm)", ylim=(0, 1.03), xlim=(0, 30), title="Excitation left at equal pulse energy")
    b.grid(True)
    b.legend()
    style.save(fig, OUT / "hero.png")


def orders():
    fig = style.figure(3.7, "Second and third order act differently", "20 fs through 100 mm of fused silica at 1300 nm, where GVD is almost zero; and the same pulse with GDD only", ACCENT)
    p, slab = Pulse("gaussian", 20, 1300), Slab("fused silica", 100)
    full = PulseField.from_pulse(p, phase=slab)
    fixed = full.apply(compensation(slab, 1300, (2, 3)))
    gdd = PulseField.from_pulse(p, phase=SpectralPhase(slab.coefficients(1300).gdd_fs2))
    t = np.linspace(-120, 220, 700)
    a, b = fig.add_axes((0.07, 0.16, 0.41, 0.54)), fig.add_axes((0.56, 0.16, 0.41, 0.54))
    for f, c, name in ((PulseField.from_pulse(p), style.MUTED, "input"), (gdd, style.SERIES[0], "GDD only"), (full, style.SERIES[1], "all orders")):
        a.plot(t, np.interp(t, f.grid.t, f.power_w) / p.peak_power_w, color=c, label=name, ls="--" if name == "input" else "-")
    for f, c, name in ((PulseField.from_pulse(p), style.MUTED, "input"), (full.apply(compensation(slab, 1300, (2,))), style.SERIES[0], "GDD compensated"), (fixed, style.SERIES[2], "GDD and TOD compensated")):
        b.plot(t, np.interp(t, f.grid.t, f.power_w) / p.peak_power_w, color=c, label=name, ls="--" if name == "input" else "-")
    for ax, title in ((a, "After the glass"), (b, "With a compensating phase")):
        ax.set(xlabel="time (fs)", ylabel="power / input peak", title=title, xlim=(t[0], t[-1]), ylim=(-0.02, 1.05))
        ax.grid(True)
        ax.legend()
    style.save(fig, OUT / "third_order.png")


if __name__ == "__main__":
    hero()
    orders()
