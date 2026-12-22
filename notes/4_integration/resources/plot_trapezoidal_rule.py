"""Figures for trapezoidal_rule.md. Run: python plot_trapezoidal_rule.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "4_integration")]

from numviz import C, save, use_style
from scipy.special import iv
from trapezoid_rule.implementation.trapezoid_rule import trapezoid_rule

use_style()


def f(x):
    return 1 / x


def panels():
    x = np.linspace(0.93, 2.07, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.7), sharey=True)
    for ax, n in zip(axes, (1, 2, 4)):
        node = np.linspace(1, 2, n + 1)
        ax.fill_between(node, 0, f(node), color=C.orange, alpha=0.22, lw=0)
        ax.vlines(node, 0, f(node), color=C.orange, lw=1.2)
        ax.plot(x, f(x), color=C.blue, label="$1/x$")
        ax.plot(node, f(node), "o-", color=C.orange, mec="white", label="chords")
        ax.set_title(f"n = {n}: {trapezoid_rule(f, 1, 2, n):.4f}")
        ax.set(xlabel="x", ylim=(0, 1.15), xticks=[1, 1.25, 1.5, 1.75, 2])
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="lower left", frameon=True, facecolor="white", edgecolor="none",
                   bbox_to_anchor=(0.12, 0.02))
    fig.tight_layout()
    save(fig, __file__, "trapezoidal_rule_panels.svg")


def heights():
    # Deviation from f(m) on one panel of the model f(m + t) = f(m) + t^2 / 2 (h = 1).
    t = np.linspace(-0.5, 0.5, 300)
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.plot(t, t**2 / 2, color=C.blue)
    ax.fill_between(t, 0, t**2 / 2, color=C.blue, alpha=0.12, lw=0)
    ax.axhline(1 / 8, xmin=0.05, xmax=0.69, color=C.orange)
    ax.axhline(1 / 24, xmin=0.05, xmax=0.69, color=C.blue, ls="--", lw=1.5)
    ax.axhline(0, xmin=0.05, xmax=0.69, color=C.aqua)
    ax.text(0.52, 1 / 8, "chord (trapezoid)", color=C.orange, va="center")
    ax.text(0.52, 1 / 24, "true mean height", color=C.blue, va="center")
    ax.text(0.52, 0, "midpoint sample", color=C.aqua, va="center")
    for y0, y1, label in ((1 / 24, 1 / 8, r"too high by $h^2f''/12$"),
                          (0, 1 / 24, r"too low by $h^2f''/24$")):
        ax.annotate("", (0.57, y1 - 0.005), xytext=(0.57, y0 + 0.005), arrowprops=dict(arrowstyle="<->", color=C.red))
        ax.text(0.6, (y0 + y1) / 2, label, color=C.red, va="center")
    ax.set(xlim=(-0.55, 0.98), ylim=(-0.012, 0.14), xticks=[-0.5, 0, 0.5],
           xticklabels=["$m-h/2$", "$m$", "$m+h/2$"], yticks=[0, 1 / 24, 1 / 8],
           yticklabels=["$0$", r"$h^2f''/24$", r"$h^2f''/8$"], ylabel="height above f(m)",
           title="The true mean lies nearer the midpoint than the chord")
    save(fig, __file__, "trapezoidal_rule_vs_midpoint.svg")


def convergence():
    n = 2 ** np.arange(0, 11)
    smooth = [abs(np.log(2) - trapezoid_rule(f, 1, 2, k)) for k in n]
    root = [abs(2 / 3 - trapezoid_rule(np.sqrt, 0, 1, k)) for k in n]
    m = np.arange(1, 14)
    exact = 2 * np.pi * iv(0, 1)
    periodic = [abs(exact - trapezoid_rule(lambda x: np.exp(np.cos(x)), 0, 2 * np.pi, k)) for k in m]
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.loglog(n, root, "s-", color=C.red, ms=5, label=r"$\sqrt{x}$ on [0, 1]: order 3/2")
    ax.loglog(n, smooth, "o-", color=C.orange, ms=5, label=r"$1/x$ on [1, 2]: order 2")
    ax.loglog(m, np.maximum(periodic, 1e-15), "D-", color=C.aqua, ms=5,
              label=r"$e^{\cos x}$ over one period")
    ax.set(xlabel="number of panels n", ylabel="absolute error", ylim=(1e-16, 30),
           title="One rule, three very different convergence rates")
    ax.legend(loc="lower right")
    save(fig, __file__, "trapezoidal_rule_convergence.svg")


if __name__ == "__main__":
    panels()
    heights()
    convergence()
