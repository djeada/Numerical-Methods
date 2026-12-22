"""Figures for cubic_spline_interpolation.md. Run: python plot_cubic_spline_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def joins():
    x, y = np.array([0.0, 1, 2, 4, 5]), np.array([0.0, 2, 1, 3, 2])
    s = CubicSpline(x, y, bc_type="natural")
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 7.8), sharex=True, height_ratios=[1.5, 1, 1])
    titles = ("Four cubics that look like one curve", "Slope: still smooth", "Curvature: straight lines that meet")
    for order, (ax, title) in enumerate(zip(axes, titles)):
        for i in range(4):
            t = np.linspace(x[i], x[i + 1], 120)
            ax.plot(t, s(t, order), color=C.orange if i % 2 == 0 else C.violet)
        ax.plot(x, s(x, order), "o", color=C.ink, ms=6, zorder=5)
        ax.set_title(title)
    for i, m in enumerate(np.round(s(x, 2), 2) + 0.0):
        axes[2].annotate(f"{m:.2f}", (x[i], m), xytext=(7, 6 if m >= 0 else -13), textcoords="offset points", fontsize=10)
    axes[0].set(ylabel="S(x)")
    axes[1].set(ylabel="S'(x)")
    axes[2].set(ylabel="S''(x)", xlabel="x", ylim=(-8, 6.5), xlim=(-0.2, 5.4))
    fig.tight_layout()
    save(fig, __file__, "cubic_spline_joins.svg")


def convergence():
    q = np.linspace(0, 1, 50001)
    counts = 2 ** np.arange(2, 8)
    h = 1 / counts
    cases = [
        ("natural, $e^x$ (curved ends)", np.exp, "natural", C.red, "o-"),
        (r"natural, $\sin 2\pi x$ (flat ends)", lambda t: np.sin(2 * np.pi * t), "natural", C.orange, "o-"),
        ("exact end slopes, $e^x$", np.exp, ((1, 1.0), (1, np.e)), C.aqua, "s-"),
    ]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for label, f, bc, color, mark in cases:
        err = [np.abs(CubicSpline(t, f(t), bc_type=bc)(q) - f(q)).max() for t in (np.linspace(0, 1, n + 1) for n in counts)]
        ax.loglog(h, err, mark, color=color, ms=6, label=label)
    ax.loglog(h, 0.2 * h**2, ":", color=C.gray, lw=1.5)
    ax.loglog(h, 0.0012 * h**4, "--", color=C.gray, lw=1.5)
    ax.text(0.0088, 1.5e-4, "slope 2", color=C.gray)
    ax.text(0.0125, 4e-12, "slope 4", color=C.gray)
    ax.set(xlabel="knot spacing h", ylabel="largest error on [0, 1]", ylim=(1e-12, 3),
           title="The end condition decides the order")
    ax.legend(loc="upper left", fontsize=10)
    save(fig, __file__, "cubic_spline_convergence.svg")


def overshoot():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    x, y = np.arange(8.0), np.repeat([0.0, 1.0], 4)
    q = np.linspace(0, 7, 700)
    ax = axes[0]
    ax.axhspan(0, 1, color=C.light, alpha=0.35, lw=0)
    ax.plot(q, CubicSpline(x, y, bc_type="natural")(q), color=C.orange, label="natural cubic spline")
    ax.plot(q, PchipInterpolator(x, y)(q), "--", color=C.aqua, label="PCHIP")
    ax.plot(x, y, "o", color=C.ink, ms=6)
    ax.set(xlabel="x", ylabel="y", ylim=(-0.2, 1.5), title="A jump makes the spline ring")
    ax.legend(loc="upper left")
    x = np.arange(13.0)
    q = np.linspace(0, 12, 900)
    ax = axes[1]
    ax.plot(q, CubicSpline(x, x == 6, bc_type="natural")(q), color=C.orange)
    ax.plot(x, x == 6, "o", color=C.ink, ms=6)
    ax.set(xlabel="x", ylabel="change in S", ylim=(-0.25, 1.15), title="Raising one value: the effect fades")
    fig.tight_layout()
    save(fig, __file__, "cubic_spline_overshoot.svg")


if __name__ == "__main__":
    joins()
    convergence()
    overshoot()
