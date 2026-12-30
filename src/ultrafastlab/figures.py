"""Figures as SVG (always) and PNG (with matplotlib), tables as CSV.  A result that a check calls unreliable says so in the title."""
from __future__ import annotations

import csv
import io
from pathlib import Path

import numpy as np
from opticalagent_core.figure import SERIES, Figure, to_svg

from .checks import LEVELS

MARK = {"ok": "", "caution": "", "unreliable": "UNRELIABLE GRID: "}
NOTE = {"ok": "simulation; numerical checks: ok", "caution": "simulation; numerical checks: caution, see the list", "unreliable": "numerical checks failed: do not use"}


def curve(title: str, xlabel: str, ylabel: str, series: list, pulses=(), **options) -> Figure:
    """Line figure.  ``series`` holds dicts with name, x, y; ``pulses`` are the sampled pulses behind the curves."""
    st = max((p.status for p in pulses), key=LEVELS.index, default="ok")
    clean = [{**s, "x": [float(v) for v in s["x"]], "y": [float(v) for v in s["y"]]} for s in series]
    return Figure(MARK[st] + title, xlabel, ylabel, series=clean, caption=NOTE[st], **{"width": 560.0, "height": 280.0, **options})


def svg(fig: Figure) -> str:
    return to_svg(fig)


def save_png(fig: Figure, path: Path, dpi: int = 200) -> bool:
    """Write the line figure as PNG.  Returns False if matplotlib is not installed."""
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure as Canvas
    except ImportError:
        return False
    page = Canvas(figsize=(fig.width / 80, fig.height / 80 + 0.25), facecolor="white", layout="constrained")
    FigureCanvasAgg(page)
    ax = page.add_subplot()
    for i, s in enumerate(fig.series):
        ax.plot(s["x"], s["y"], "o" if s.get("points") else "--" if s.get("dash") else "-", color=s.get("color") or SERIES[i % len(SERIES)],
                lw=s.get("width", 1.6), ms=3.5, label=s["name"].replace("$", r"\$"))
    for x, label in fig.vlines:
        ax.axvline(x, color="#191919", lw=0.7, ls="--")
        ax.annotate(label, (x, 0.95), xycoords=("data", "axes fraction"), xytext=(4, 0), textcoords="offset points", fontsize=8)
    for y, label in fig.hlines:
        ax.axhline(y, color="#191919", lw=0.7, ls="--")
        ax.annotate(label, (0.99, y), xycoords=("axes fraction", "data"), xytext=(0, 3), textcoords="offset points", fontsize=8, ha="right")
    ax.set_title(fig.title, fontsize=10, fontweight="bold", loc="left")
    ax.set(xlabel=fig.xlabel, ylabel=fig.ylabel, xlim=fig.xlim, ylim=fig.ylim)
    ax.grid(color="#e7e7e7", lw=0.6)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    if len(fig.series) > 1:
        ax.legend(fontsize=8, frameon=False)
    page.supxlabel(fig.caption, fontsize=7, color="#666666", x=0.01, ha="left")
    page.savefig(path, dpi=dpi, metadata={"Software": None})
    return True


def csv_text(columns: dict) -> str:
    """Table with one column per entry; the unit belongs into the column name."""
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(columns)
    w.writerows([f"{v:.9g}" if isinstance(v, (float, np.floating)) else v for v in r] for r in zip(*columns.values(), strict=True))
    return out.getvalue()


def text_table(columns: dict) -> str:
    body = [[f"{v:.5g}" if isinstance(v, (float, np.floating)) else str(v) for v in r] for r in zip(*columns.values(), strict=True)]
    wide = [max(len(str(k)), *(len(r[i]) for r in body)) for i, k in enumerate(columns)]
    return "\n".join("  ".join(str(v).rjust(w) for v, w in zip(r, wide)) for r in [list(columns), *body])
