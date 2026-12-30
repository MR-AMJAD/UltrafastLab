"""Is a wrong rms width ever called converged?   python -m validation.reliability [results.json]

Strong third-order, fourth-order and mixed dispersion of both pulse shapes on the automatic grid, on windows 4, 16 and 64 times shorter, and with a coarse time
step.  Every error is measured against the closed form in ``extended_references.py``.  Limits: ``reliability_limits.json``.
"""
import hashlib
import json
import math
import platform
import sys
import time
import warnings
from pathlib import Path

import numpy as np

import ultrafastlab as uf

from . import extended_references as ref

HERE = Path(__file__).resolve().parent
PHASES = (("none", 0, 0, 0), ("second order", 3000, 0, 0), ("third order", 0, 6.0e4, 0), ("strong third order", 0, 1.0e6, 0), ("fourth order", 0, 0, 2.0e6),
          ("negative fourth order", 0, 0, -2.0e6), ("strong fourth order", 0, 0, 2.0e7), ("mixed", 600, -2.0e4, 1.5e6), ("strong mixed", -3000, 2.0e5, 5.0e6))
PULSES = (("gaussian", 40), ("sech2", 40), ("gaussian", 20), ("sech2", 20), ("sech2", 12))
GRIDS = (("automatic", 1, 1), ("window / 4", 4, 1), ("window / 16", 16, 1), ("window / 64", 64, 1), ("step x 8", 8, 8))


def rows():
    for shape, fwhm in PULSES:
        p = uf.Pulse(shape, fwhm, 900)
        for name, gdd, tod, fod in PHASES:
            phase, case = uf.SpectralPhase(gdd, tod, fod), f"{shape}, {fwhm} fs, {name}"
            mean, var = ref.delay_and_variance(shape, fwhm, gdd, tod, fod)
            try:
                auto = uf.suggest_grid(p, phase)
            except uf.SamplingError as e:
                yield {"case": case, "grid": "automatic", "refused": str(e)}
                continue
            for label, less, step in GRIDS:
                if auto.samples // less < 64:
                    continue
                t = time.perf_counter()
                f = uf.PulseField.from_pulse(p, uf.TimeGrid(auto.samples // less, auto.step_fs * step), phase)
                m, s = f.moments(), f.spectral_moments()
                yield {"case": case, "grid": label, "samples": f.grid.samples, "window_in_input_fwhm": f.grid.window_fs / fwhm, "variance_error": abs(m["rms_fs"] ** 2 / var - 1), "rms_width_error": abs(m["rms_fs"] / math.sqrt(var) - 1),
                       "mean_error": abs(m["mean_fs"] - mean) / math.sqrt(var), "moments": m["status"], "status": f.status,
                       "spectral_variance_error": abs(s["rms_fs"] ** 2 / var - 1), "spectral_mean_error": abs(s["mean_fs"] - mean) / math.sqrt(var), "seconds": round(time.perf_counter() - t, 3)}


def judge(got, limits):
    ran = [r for r in got if "refused" not in r]
    off = lambda r: not max(r["variance_error"], r["mean_error"]) <= limits["largest_error_of_a_converged_result"]
    # the spectral moments need a window that holds the undispersed pulse and a step that holds the spectrum; see VALIDATION_EXTENDED.md
    fine = [r for r in ran if r["grid"] != "step x 8" and r["window_in_input_fwhm"] >= 20]
    worst = lambda key, part: max((r[key] for r in part), default=0.0)
    return {"calculations": len(ran), "refused": len(got) - len(ran), "converged and right": sum(r["moments"] == "converged" and not off(r) for r in ran),
            "unresolved and wrong": sum(r["moments"] != "converged" and off(r) for r in ran), "unresolved although right": sum(r["moments"] != "converged" and not off(r) for r in ran),
            "converged although wrong": sum(r["moments"] == "converged" and off(r) for r in ran),
            "largest variance error called converged": worst("variance_error", [r for r in ran if r["moments"] == "converged"]),
            "largest variance error of the spectral moments": worst("spectral_variance_error", fine), "largest mean error of the spectral moments": worst("spectral_mean_error", fine),
            "largest number of samples": worst("samples", ran)}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    raw = (HERE / "reliability_limits.json").read_bytes().replace(b"\r\n", b"\n")
    limits = json.loads(raw)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        got = list(rows())
    s = judge(got, limits)
    passed = {"no wrong result is called converged": s["converged although wrong"] == 0,
              "spectral moments, variance": s["largest variance error of the spectral moments"] <= limits["spectral_moments_variance"],
              "spectral moments, mean delay": s["largest mean error of the spectral moments"] <= limits["spectral_moments_mean"],
              "sample limit": s["largest number of samples"] <= limits["largest_samples"]}
    for k, v in {**s, **passed}.items():
        print(f"{k}: {v:.2g}" if isinstance(v, float) else f"{k}: {v}")
    if argv:
        d = {"package": uf.__version__, "python": platform.python_version(), "numpy": np.__version__, "limits_sha256": hashlib.sha256(raw).hexdigest(), "summary": s, "passed": passed, "rows": got}
        Path(argv[0]).write_text(json.dumps(d, indent=1) + "\n", encoding="utf-8", newline="\n")
    return 0 if all(passed.values()) else 1


if __name__ == "__main__":
    sys.exit(main())
