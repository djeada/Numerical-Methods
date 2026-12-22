"""Figures for relaxation_method.md. Run: python plot_relaxation_method.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def cobweb(ax, g, x, steps, **style):
    """Draw x -> (x, g(x)) -> (g(x), g(x)) for a number of steps."""
    px, py = [x], [x]
    for _ in range(steps):
        y = g(x)
        px += [x, y]
        py += [y, y]
        x = y
    ax.plot(px, py, lw=1.5, **style)
    ax.plot(px[0], py[0], "o", color=style["color"], mec="white")


def rearrangements():
    maps = [
        (lambda x: (x * x + 2) / 3, r"$g_1(x)=(x^2+2)/3$", (0.0, 1.9, 2.05), "finds 1, flees 2"),
        (lambda x: 3 - 2 / x, r"$g_2(x)=3-2/x$", (0.98, 1.1, 2.9), "finds 2, flees 1"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5))
    x = np.linspace(0, 3, 400)
    for ax, (g, name, starts, verdict) in zip(axes, maps):
        ax.plot(x, x, "--", color=C.gray, lw=1.4, label="y = x")
        with np.errstate(divide="ignore"):
            ax.plot(x, g(x), color=C.blue, label=name)
        cobweb(ax, g, starts[0], 12 if starts[0] == 0 else 4, color=C.orange if starts[0] == 0 else C.red)
        cobweb(ax, g, starts[1], 20, color=C.orange)
        cobweb(ax, g, starts[2], 8, color=C.red if starts[0] == 0 else C.orange)
        ax.plot([1, 2], [1, 2], "o", color=C.ink, zorder=5)
        ax.set(xlim=(-0.05, 3), ylim=(-0.05, 3), xlabel="$x_n$", title=f"{name}\n{verdict}")
        ax.set_aspect("equal")
        ax.legend(loc="upper left")
    axes[0].set_ylabel("$x_{n+1}$")
    fig.tight_layout()
    save(fig, __file__, "relaxation_rearrangements.svg")


def rescue():
    def g(x):
        return 1 - x**3

    w = 0.4
    maps = [
        (g, r"$1-x^3$", C.red, "Plain: spirals out", 9),
        (lambda x: (1 - w) * x + w * g(x), r"$0.6x+0.4(1-x^3)$", C.orange,
         "Relaxed with ω = 0.4: settles", 9),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5))
    x = np.linspace(0, 1.05, 300)
    for ax, (func, name, colour, title, steps) in zip(axes, maps):
        ax.plot(x, x, "--", color=C.gray, lw=1.4, label="y = x")
        ax.plot(x, func(x), color=C.blue, label=name)
        cobweb(ax, func, 0.5, steps, color=colour)
        ax.plot(0.6823278, 0.6823278, "o", color=C.ink, zorder=5)
        ax.set(xlim=(-0.03, 1.05), ylim=(-0.03, 1.05), xlabel="$x_n$", title=title)
        ax.set_aspect("equal")
        ax.legend(loc="lower left", bbox_to_anchor=(0.3, 0.13))
    axes[0].set_ylabel("$x_{n+1}$")
    fig.tight_layout()
    save(fig, __file__, "relaxation_rescue.svg")


def omega():
    def iterations(w, x=0.9, tol=1e-6):
        for n in range(1, 100000):
            new = (1 - w) * x + w * (x * x + 2) / 3
            if abs(new - x) < tol:
                return n
            x = new

    ws = np.arange(0.1, 5.95, 0.1)
    fig, ax = plt.subplots()
    ax.semilogy(ws, [iterations(w) for w in ws], "o", ms=5, color=C.orange, label="measured")
    fine = np.linspace(0.08, 5.95, 600)
    q = np.abs(1 - fine / 3)
    with np.errstate(divide="ignore"):
        ax.semilogy(fine, np.log(1e-6) / np.log(q), "--", color=C.gray,
                    label=r"theory, $\ln 10^{-6}/\ln|1-\omega/3|$")
    ax.plot(1, iterations(1.0), "o", ms=9, color=C.blue, label="plain iteration, ω = 1")
    ax.set(xlabel="relaxation factor ω", ylabel="iterations to stop", ylim=(2, 1500),
           title="The best factor is ω = 1/(1 - g') = 3")
    ax.legend(loc="upper center")
    save(fig, __file__, "relaxation_omega.svg")


if __name__ == "__main__":
    rearrangements()
    rescue()
    omega()
