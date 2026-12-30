"""Six demonstrations with invented pulses.  Every number and curve is calculated when the demonstration runs."""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import numpy as np
from opticalagent_core.digest import pretty_json
from opticalagent_core.report import Svg, render

from . import __version__, focal
from .dispersion import Slab, SpectralPhase, Stack, broadened_fwhm, compensation
from .engines import rounded
from .field import PulseField, suggest_grid
from .figures import csv_text, curve, save_png, svg, text_table
from .materials import RangeError, material, material_names
from .multiphoton import Excitation, compare
from .pulse import SHAPES, Pulse

TEMPLATE = Path(__file__).resolve().parent / "data" / "explorer.html"
ALL_HELD = ("pulse energy", "average power", "repetition rate")
CASES = {                                                      # name: pulse, material, largest thickness in mm
    "800 nm, 40 fs Gaussian, fused silica": (Pulse("gaussian", 40, 800), "fused silica", 40.0),
    "1030 nm, 60 fs sech-squared, calcium fluoride": (Pulse("sech2", 60, 1030), "calcium fluoride", 80.0),
    "1300 nm, 20 fs Gaussian, fused silica": (Pulse("gaussian", 20, 1300), "fused silica", 80.0),
}


def _cut(f, half, points=241):
    t = np.linspace(-half, half, points)
    return t, np.interp(t, f.grid.t, f.power_w)


def _spectrum(f, floor=1e-3):
    lam, s = f.spectral_density("nm", floor)
    return lam, s / s.max()


def shapes():
    """Gaussian and sech-squared pulse of the same width."""
    ps = [Pulse(s, 100, 1030, 10) for s in SHAPES]
    fs = [PulseField.from_pulse(p) for p in ps]
    rows = [p.summary() | {"average_power_mw_at_50_mhz": p.average_power_mw(50)} for p in ps]
    spectra = [f.spectral_density("nm", 1e-4) for f in fs]
    return {"title": "Two pulse shapes of equal width", "inputs": {"fwhm_fs": 100, "wavelength_nm": 1030, "energy_nj": 10, "repetition_rate_mhz": 50},
            "results": {r["shape"]: r for r in rows}, "tables": {"pulses": {k: [r[k] for r in rows] for k in rows[0]}},
            "figures": {"time": curve("Power, 10 nJ and 100 fs", "time (fs)", "power (kW)", [{"name": p.shape, "x": t, "y": 1e-3 * y} for p, f in zip(ps, fs) for t, y in [_cut(f, 250)]], fs),
                        "spectrum": curve("Energy per wavelength", "wavelength (nm)", "nJ / nm", [{"name": p.shape, "x": x, "y": y} for p, (x, y) in zip(ps, spectra)], fs, xlim=(1000, 1062))},
            "notes": ["Width means the full width at half maximum of the power.  At equal energy and width the sech-squared pulse has the lower peak and the narrower spectrum."]}


def broadening_800():
    """Broadening in fused silica and compensation at 800 nm."""
    p, slab = Pulse("gaussian", 30, 800), Slab("fused silica", 20)
    g = suggest_grid(p, slab)
    f0 = PulseField.from_pulse(p, g)
    f1 = f0.apply(slab)
    f2, f3 = f1.apply(compensation(slab, 800, (2,))), f1.apply(compensation(slab, 800, (2, 3)))
    names, fs = ["input", "after 20 mm", "GDD compensated", "GDD and TOD compensated"], [f0, f1, f2, f3]
    L = np.linspace(0, 40, 21)
    width = [PulseField.from_pulse(p, phase=Slab("fused silica", v)).fwhm_fs for v in L]
    gdd = material("fused silica").beta_derivatives(800)[2]
    return {"title": "Dispersion of fused silica at 800 nm and its compensation", "inputs": {**p.summary(), "material": "fused silica", "length_mm": 20},
            "results": {"coefficients": slab.coefficients(800).as_dict(), **{n: f.summary() for n, f in zip(names, fs)}},
            "tables": {"stages": {"stage": names, "fwhm_fs": [f.fwhm_fs for f in fs], "peak_power_kw": [1e-3 * f.peak_power_w for f in fs], "energy_nj": [f.energy_nj for f in fs],
                                  "skewness": [f.moments()["skewness"] for f in fs]},
                       "thickness": {"length_mm": L, "fwhm_fs": width, "fwhm_gdd_formula_fs": [broadened_fwhm(30, gdd * v) for v in L]}},
            "figures": {"time": curve("30 fs at 800 nm through 20 mm of fused silica", "time (fs)", "power (kW)",
                                      [{"name": n, "x": t, "y": 1e-3 * y, "dash": n == "input"} for n, f in zip(names[:3], fs) for t, y in [_cut(f, 160)]], fs[:3]),
                        "thickness": curve("Pulse width against glass thickness", "fused silica (mm)", "FWHM (fs)", [{"name": "sampled pulse", "x": L, "y": width, "points": True},
                                                                                                                    {"name": "formula for pure GDD", "x": L, "y": [broadened_fwhm(30, gdd * v) for v in L]}], fs)},
            "notes": ["The compensation is a specified spectral phase.  No grating, prism or mirror is modelled."]}


def third_order_1300():
    """Near the zero of GVD the third order dominates."""
    p, slab = Pulse("gaussian", 20, 1300), Slab("fused silica", 100)
    g = suggest_grid(p, slab)
    f0 = PulseField.from_pulse(p, g)
    f1 = f0.apply(slab)
    f2, f3 = f1.apply(compensation(slab, 1300, (2,))), f1.apply(compensation(slab, 1300, (2, 3)))
    names, fs = ["input", "after 100 mm", "GDD compensated", "GDD and TOD compensated"], [f0, f1, f2, f3]
    refused = []
    try:
        material("water").dispersion(1300)
    except RangeError as e:
        refused.append(str(e))
    return {"title": "Third-order dispersion of fused silica at 1300 nm", "inputs": {**p.summary(), "material": "fused silica", "length_mm": 100},
            "results": {"coefficients": slab.coefficients(1300).as_dict(), "refused request": refused[0], **{n: f.summary() for n, f in zip(names, fs)}},
            "tables": {"stages": {"stage": names, "fwhm_fs": [f.fwhm_fs for f in fs], "peak_power_kw": [1e-3 * f.peak_power_w for f in fs],
                                  "skewness": [f.moments()["skewness"] for f in fs]}},
            "figures": {"time": curve("20 fs at 1300 nm through 100 mm of fused silica", "time (fs)", "power (kW)",
                                      [{"name": n, "x": t, "y": 1e-3 * y, "dash": n == "input"} for n, f in zip(names, fs) if n != names[2] for t, y in [_cut(f, 250, 401)]], fs)},
            "notes": ["GVD is almost zero here, so the pulse becomes asymmetric with a ringing tail instead of simply longer.  Correcting GDD alone does not help.",
                      "The index formula for water ends at 1129 nm; the request at 1300 nm is refused, not extrapolated."]}


def materials():
    """Dispersion coefficients of all materials."""
    names, waves = material_names(), (800, 1030, 1300)
    rows = []
    for n in names:
        for lam in waves:
            try:
                rows.append(material(n).dispersion(lam) | {"note": ""})
            except RangeError:
                rows.append({"material": n, "wavelength_nm": float(lam), "index": "-", "group_index": "-", "gvd_fs2_per_mm": "-", "tod_fs3_per_mm": "-", "fod_fs4_per_mm": "-",
                             "index_relative_to": material(n).index_relative_to, "derivative_status": "-", "note": "outside the range of the index"})
    lines = []
    for n in names:
        m = material(n)
        lam = np.linspace(max(600, m.valid_nm[0]), min(1700, m.valid_nm[1]), 80)
        lines.append({"name": n, "x": lam, "y": [m.beta_derivatives(v, 2)[2] for v in lam]})
    return {"title": "Group velocity dispersion of three materials", "inputs": {"wavelengths_nm": waves},
            "results": {n: material(n).data() for n in names},
            "tables": {"coefficients": {k: [r[k] for r in rows] for k in rows[0]}},
            "figures": {"gvd": curve("Group velocity dispersion", "wavelength (nm)", "GVD (fs2/mm)", lines, hlines=[(0, "")])},
            "notes": ["The range of the index and the range of its derivatives are different.  GVD of water is supported by a second formula from 450 to 800 nm only; near 1030 nm three published formulas "
                      "do not even agree about its sign.", "The index of fused silica and calcium fluoride is relative to air, that of water relative to vacuum; nothing is converted.", "Sapphire, BK7, SF10 and air have no verified data and are refused."]}


def excitation():
    """What broadening costs, and why the held quantity matters."""
    p = Pulse("gaussian", 50, 1030, 2)
    ref = Excitation(p, 40)
    gdd = np.linspace(0, 6000, 25)
    fs = [PulseField.from_pulse(p, phase=SpectralPhase(d)) for d in gdd]
    ratio = {n: [compare(ref, Excitation(f, 40), n, ALL_HELD)["relative_excitation"] for f in fs] for n in (2, 3)}
    f = fs[8]
    low = {"2000 fs2, same energy and rate": (compare(ref, Excitation(f, 40), n, ALL_HELD) for n in (2, 3)),
           "50 fs, same average power, half the rate": (compare(ref, Excitation(p.with_average_power(80, 20), 20), n, "average power") for n in (2, 3)),
           "50 fs, same rate, half the energy": (compare(ref, Excitation(p.with_average_power(40, 40), 40), n, "repetition rate") for n in (2, 3)),
           "50 fs, same energy, half the rate": (compare(ref, Excitation(p, 20), n, "pulse energy") for n in (2, 3))}
    low = {k: [c["relative_excitation"] for c in v] for k, v in low.items()}
    return {"title": "Relative two- and three-photon excitation", "inputs": {**p.summary(), "repetition_rate_mhz": 40},
            "results": {"factors at 2000 fs2, order 3": compare(ref, Excitation(f, 40), 3, ALL_HELD)},
            "tables": {"broadening": {"gdd_fs2": gdd, "fwhm_fs": [v.fwhm_fs for v in fs], "relative_2p": ratio[2], "relative_3p": ratio[3]},
                       "conditions": {"change": list(low), "relative_2p": [v[0] for v in low.values()], "relative_3p": [v[1] for v in low.values()]}},
            "figures": {"broadening": curve("Excitation left at equal pulse energy and rate, 50 fs at 1030 nm", "GDD (fs2)", "relative to the shortest pulse",
                                            [{"name": "two-photon", "x": gdd, "y": ratio[2]}, {"name": "three-photon", "x": gdd, "y": ratio[3]}], fs, ylim=(0, 1.05))},
            "notes": ["Ratios only.  They say nothing about how much light is suitable for a sample."]}


def focus():
    """Time and space combined: dispersion of the pulse and the vectorial focus of ThreePhotonSim."""
    p = Pulse("gaussian", 40, 1300)
    path = Stack(Slab("fused silica", 20), Slab("calcium fluoride", 80))
    f = PulseField.from_pulse(p, phase=path)
    rows, base = [], None
    for fill in (0.5, 0.8, 1.1):
        g = focal.vectorial(0.8, 1300, 3, 1.333, fill)
        base = base or g
        for name, q in (("transform limited", p), ("after 100 mm of material", f)):
            c = compare(Excitation(p, 1), Excitation(q, 1), 3, ALL_HELD, spatial=(base, g))
            rows.append({"pupil_fill": fill, "pulse": name, "temporal_factor": c["temporal_factor"], "spatial_factor": c["spatial_factor"], "relative_3p": c["relative_excitation"]})
    spread = focal.wavelength_spread(lambda lam: focal.vectorial(0.8, lam, 3, 1.333, 0.8), 1300, p.bandwidth_nm)
    return {"title": "Three-photon excitation with a vectorial focus", "inputs": {**p.summary(), "path": path.label, "NA": 0.8, "n_medium": 1.333, "polarization": "x"},
            "results": {"spatial factor, fill 0.5": base.as_dict(), "pulse after the path": f.summary(), "change of the spatial factor across the spectrum": spread},
            "tables": {"combined": {k: [r[k] for r in rows] for k in rows[0]}}, "figures": {},
            "notes": ["Relative to a transform-limited pulse with pupil fill 0.5, at equal energy in front of the objective.  A homogeneous, unlimited sample is assumed.",
                      "The focus is calculated at the centre wavelength only.  The last number shows how much the spatial factor changes at the half-maximum wavelengths."]}


DEMOS = {"shapes": shapes, "broadening_800": broadening_800, "third_order_1300": third_order_1300, "materials": materials, "excitation": excitation, "focus": focus}


def explorer_data(steps: int = 41) -> dict:
    """All curves of the interactive page: the page only shows them, it calculates nothing."""
    num = lambda v: [float(f"{x:.4g}") for x in v]
    out = []
    for name, (p, mat, longest) in CASES.items():
        full = Slab(mat, longest)
        grid = suggest_grid(p, full)
        f0 = PulseField.from_pulse(p, grid)
        ref, half = Excitation(p, 1), 1.6 * PulseField.from_pulse(p, grid, full).fwhm_fs + 2 * p.fwhm_fs
        lam, s = _spectrum(f0)
        pick = np.linspace(0, lam.size - 1, min(lam.size, 61)).round().astype(int)
        offset = 2 * np.pi * 299.792458 / lam[pick] - p.omega
        modes = []
        for label, orders in (("no compensation", ()), ("GDD compensated", (2,)), ("GDD and TOD compensated", (2, 3))):
            rows = {k: [] for k in ("power", "phase", "fwhm", "p2", "p3", "gdd", "tod")}
            for L in np.linspace(0, longest, steps):
                slab = Slab(mat, L)
                path = Stack(slab, compensation(slab, p.wavelength_nm, orders)) if orders else Stack(slab)
                f, c, e = f0.apply(path, strict=True), path.coefficients(p.wavelength_nm), None
                e = Excitation(f, 1)
                rows["power"].append(num(_cut(f, half, 161)[1] / p.peak_power_w))
                rows["phase"].append(num(path.phase_at(offset, p.wavelength_nm)))
                rows["fwhm"].append(f.fwhm_fs)
                rows["p2"].append(compare(ref, e, 2, ALL_HELD)["relative_excitation"])
                rows["p3"].append(compare(ref, e, 3, ALL_HELD)["relative_excitation"])
                rows["gdd"].append(c.gdd_fs2)
                rows["tod"].append(c.tod_fs3)
            modes.append({"label": label, **{k: num(v) if k not in ("power", "phase") else v for k, v in rows.items()}})
        m = material(mat)
        own = "no separate range stated" if m.dispersion_nm is None else f"{m.dispersion_nm[0]:g} to {m.dispersion_nm[1]:g} nm"
        out.append({"name": name, "material": mat, "data": f"index data {m.valid_nm[0]:g} to {m.valid_nm[1]:g} nm, relative to {m.index_relative_to}; range of the dispersion: {own}", "length": num(np.linspace(0, longest, steps)), "time": num(np.linspace(-half, half, 161)), "wavelength": [round(float(v), 2) for v in lam[pick]],
                    "spectrum": num(s[pick]), "limit_fs": p.fwhm_fs, "modes": modes})
    return {"version": __version__, "cases": out}


def explorer(path: Path) -> Path:
    """Interactive page: one file without external resources."""
    text = TEMPLATE.read_text(encoding="utf-8").replace("\"@DATA@\"", json.dumps(explorer_data(), separators=(",", ":")))
    Path(path).write_text(text, encoding="utf-8", newline="\n")
    return Path(path)


def write(name: str, out_dir: Path) -> dict:
    """Run one demonstration and write its JSON, CSV, SVG and PNG files."""
    d, folder = DEMOS[name](), Path(out_dir) / name
    folder.mkdir(parents=True, exist_ok=True)
    data = rounded(json.loads(pretty_json({"title": d["title"], "package_version": __version__, "kind": "simulation, invented inputs", "inputs": d["inputs"],
                                           "results": d["results"], "notes": d["notes"]})))
    (folder / "result.json").write_text(pretty_json(data), encoding="utf-8", newline="\n")
    for k, t in d["tables"].items():
        (folder / f"{k}.csv").write_text(csv_text(t), encoding="utf-8", newline="\n")
    for k, f in d["figures"].items():
        (folder / f"{k}.svg").write_text(svg(f).replace("<svg ", "<svg xmlns='http://www.w3.org/2000/svg' ", 1), encoding="utf-8", newline="\n")
        save_png(f, folder / f"{k}.png")
    return d


def demo(out_dir: Path) -> Path:
    """All demonstrations, one report and the interactive page.  The vectorial one is skipped, and named, without ThreePhotonSim."""
    out_dir, sections = Path(out_dir), []
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in DEMOS:
        try:
            d = write(name, out_dir)
        except ImportError as e:
            sections.append((f"Skipped: {name}", str(e)))
            continue
        sections.append((d["title"], "\n".join(textwrap.fill(n, 105) for n in d["notes"])))
        sections += [(f"{d['title']}: {k}", Svg(svg(f))) for k, f in d["figures"].items()]
        sections += [(f"{d['title']}: table {k}", text_table(t)) for k, t in d["tables"].items() if len(next(iter(t.values()))) <= 30]
    explorer(out_dir / "explorer.html")
    path = out_dir / "REPORT.html"
    path.write_text(render("UltrafastLab demonstrations", sections, assumptions=["All pulses and paths are invented; no real laser or instrument is described.",
                                                                                 "Simulation only; nothing here is a measurement."],
                           validity=["linear passive materials without loss", "one spatial mode, no space-time coupling", "excitation proportional to the n-th power of the irradiance"],
                           reproducibility={"command": "python -m ultrafastlab demo", "package_version": __version__}), encoding="utf-8", newline="\n")
    return path
