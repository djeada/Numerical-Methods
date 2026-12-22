"""Figures for golden_ratio_search.md. Run: python plot_golden_ratio_search.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


RHO = (np.sqrt(5) - 1) / 2
BEST = (330 / (2 * np.pi)) ** (1 / 3)


def area(r):
    """Surface of a closed can that holds 330 cubic centimetres."""
    return 2 * np.pi * r**2 + 660 / r


def golden(f, a, b, steps):
    """Return rows (a, b, c, d, new) where new marks the points evaluated in that step."""
    c, d, rows, new = b - RHO * (b - a), a + RHO * (b - a), [], "both"
    for _ in range(steps):
        rows.append((a, b, c, d, new))
        if f(c) < f(d):
            b, d, new = d, c, "c"
            c = b - RHO * (b - a)
        elif f(c) > f(d):
            a, c, new = c, d, "d"
            d = a + RHO * (b - a)
        else:  # a tie: the minimum lies between c and d
            a, b, new = c, d, "both"
            c, d = b - RHO * (b - a), a + RHO * (b - a)
    return rows


def brackets():
    rows = golden(area, 2.0, 7.0, 7)
    x = np.linspace(2, 7, 300)
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(7.8, 6.2), sharex=True, height_ratios=(1.1, 1)
    )
    top.plot(x, area(x), color=C.blue)
    seen = [rows[0][2], rows[0][3]] + [r[2] if r[4] == "c" else r[3] for r in rows[1:4]]
    for k, p in enumerate(seen, 1):
        top.plot(p, area(p), "o", color=C.orange, mec="white")
        top.annotate(str(k), (p, area(p)), xytext=(0, 9), textcoords="offset points",
                     color=C.orange, ha="center")
    top.set(ylabel="area A(r)", ylim=(250, 370),
            title="After the first two points, one new evaluation per step")
    for k, (a, b, c, d, new) in enumerate(rows, 1):
        bottom.plot([a, b], [k, k], color=C.blue, lw=7, alpha=0.35, solid_capstyle="butt")
        for p, tag in ((c, "c"), (d, "d")):
            fresh = new in (tag, "both")
            label = {(1, "c"): "newly evaluated", (2, "d"): "reused"}.get((k, tag))
            bottom.plot(p, k, "o", ls="none", color=C.orange, mfc=C.orange if fresh else "white", mew=1.6,
                        label=label)
    bottom.axvline(BEST, ls="--", color=C.gray, lw=1.3)
    bottom.set(xlabel="radius r (cm)", ylabel="step", yticks=range(1, 8), ylim=(7.6, 0.4))
    bottom.legend(loc="lower right")
    fig.tight_layout()
    save(fig, __file__, "golden_brackets.svg")


def accuracy():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    t = np.linspace(-1.5e-7, 1.5e-7, 1500)
    axes[0].plot(t * 1e7, (area(BEST + t) - area(BEST)) * 1e13, ".", ms=3, color=C.orange,
                 label="computed")
    axes[0].plot(t * 1e7, 6 * np.pi * t**2 * 1e13, color=C.blue, label="exact parabola")
    axes[0].set(xlabel=r"$(r-r^*)\times 10^{7}$", ylabel=r"$(A(r)-A(r^*))\times 10^{13}$",
                title="Close up, the bowl is a staircase")
    axes[0].legend(loc="upper center")
    rows = golden(area, 2.0, 7.0, 56)
    k = np.arange(len(rows))
    axes[1].semilogy(k, [(b - a) / 2 for a, b, *_ in rows], "--", color=C.gray,
                     label="half the interval")
    axes[1].semilogy(k, [abs((a + b) / 2 - BEST) for a, b, *_ in rows], "o-", ms=4, lw=1.2,
                     color=C.orange, label="error of the midpoint")
    axes[1].set(xlabel="interval reductions", ylabel=r"error $|r-r^*|$ (cm)",
                title="The interval shrinks on, the error does not")
    axes[1].legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "golden_accuracy_floor.svg")


def multimodal():
    def f(x):
        return np.sin(x) + np.sin(2 * x) + np.sin(3 * x)

    rows = golden(f, -2.0, 4.0, 40)
    x = np.linspace(-2, 4, 500)
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ax.plot(x, f(x), color=C.blue)
    a, b, c, d, _ = rows[0]
    ax.axvspan(a, c, color=C.red, alpha=0.1, lw=0)
    ax.plot([c, d], [f(c), f(d)], "o", color=C.orange, mec="white")
    ax.annotate("$x_1$", (c, f(c)), xytext=(8, 0), textcoords="offset points", color=C.orange)
    ax.annotate("$x_2$", (d, f(d)), xytext=(-6, 9), textcoords="offset points", color=C.orange)
    end = (rows[-1][0] + rows[-1][1]) / 2
    ax.plot(end, f(end), "X", color=C.red, ms=10)
    ax.annotate("returned: 1.815", (end, f(end)), xytext=(1.2, -1.5), color=C.red,
                arrowprops=dict(arrowstyle="->", color=C.red))
    ax.plot(-0.66729, f(-0.66729), "o", color=C.ink)
    ax.annotate("true minimum: -0.667", (-0.66729, f(-0.66729)), xytext=(-0.3, -2.45),
                color=C.ink)
    ax.text(-1.95, 1.9, "discarded in step 1", color=C.red)
    ax.set(xlabel="x", ylabel="f(x)", ylim=(-2.8, 2.8),
           title="With several valleys, the best one can be thrown away")
    save(fig, __file__, "golden_multimodal.svg")


if __name__ == "__main__":
    brackets()
    accuracy()
    multimodal()
