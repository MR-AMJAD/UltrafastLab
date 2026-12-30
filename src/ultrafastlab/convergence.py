"""Does a result stay the same when the time window is doubled and the time step halved?"""
from __future__ import annotations

import warnings

from .checks import SamplingError
from .field import PulseField, TimeGrid, suggest_grid


def refine(pulse, phase=None, grid: TimeGrid | None = None, tolerance: float = 1e-6, fwhm_tolerance: float = 1e-4) -> dict:
    """Repeat a calculation with twice the window, half the step, and both.

    ``status`` is "converged" when rms width and mean delay (relative to the rms width) change by less than ``tolerance``, the FWHM by less than
    ``fwhm_tolerance``, and the checks of the first grid call the moments resolved.  In every other case, also when a finer grid would exceed the
    sample limit, it is "unresolved" and ``reasons`` says why.  The longest grid has four times the samples of the first one.
    """
    if not (0 < tolerance < 1 and 0 < fwhm_tolerance < 1):
        raise ValueError("tolerances must lie between 0 and 1")
    grid = grid or suggest_grid(pulse, phase)
    rows, reasons, first = [], [], None
    for name, more, finer in (("used", 1, 1), ("twice the window", 2, 1), ("half the step", 2, 2), ("both", 4, 2)):
        try:
            g = TimeGrid(more * grid.samples, grid.step_fs / finer)
        except SamplingError:
            reasons.append(f"{name}: {more * grid.samples} samples exceed the limit")
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")                                    # the status of every grid is in the table
            f = PulseField.from_pulse(pulse, g, phase)
        m = f.moments()
        row = {"grid": name, "samples": g.samples, "step_fs": g.step_fs, "fwhm_fs": f.fwhm_fs, "rms_fs": m["rms_fs"], "mean_fs": m["mean_fs"], "status": f.status}
        first = first or row
        row |= {"fwhm_change": abs(row["fwhm_fs"] / first["fwhm_fs"] - 1), "rms_change": abs(row["rms_fs"] / first["rms_fs"] - 1),
                "mean_change": abs(row["mean_fs"] - first["mean_fs"]) / first["rms_fs"]}
        rows.append(row)
        if name == "used" and m["status"] != "converged":
            reasons.append("used: " + ", ".join(f"{c.code} {c.value:.2g}" for c in f.moment_checks if c.level != "ok"))
        for key, limit in (("rms_change", tolerance), ("mean_change", tolerance), ("fwhm_change", fwhm_tolerance)):
            if not row[key] <= limit:
                reasons.append(f"{name}: {key} {row[key]:.2g} exceeds {limit:g}")
    return {"status": "unresolved" if reasons else "converged", "reasons": reasons, "rows": rows}
