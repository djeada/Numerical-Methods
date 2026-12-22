"""Figures for taylor_series.md. Run: python plot_taylor_series.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from math import factorial

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def exp_poly(x, degree):
    return sum(x**k / factorial(k) for k in range(degree + 1))


def sine_polynomials():
    x = np.linspace(-0.3, 8.5, 400)
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    ax.plot(x, np.sin(x), color=C.blue, lw=2.6, label=r"$\sin x$")
    for degree, color in ((1, C.yellow), (5, C.orange), (9, C.aqua), (13, C.violet)):
        p = sum((-1) ** (k // 2) * x**k / factorial(k) for k in range(1, degree + 1, 2))
        ax.plot(x, np.where(np.abs(p) < 2.2, p, np.nan), color=color, lw=1.7, label=f"degree {degree}")
    ax.plot(0, 0, "o", color=C.ink)
    ax.set(ylim=(-1.6, 2.9), xlabel="x", ylabel="value", title="Each extra term follows the sine a little further")
    ax.legend(loc="upper center", ncol=5, fontsize=10, columnspacing=1.2, handlelength=1.5)
    save(fig, __file__, "taylor_series_sine.svg")


def remainder():
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    n = np.arange(0, 21)
    for x, color in ((0.5, C.orange), (1.0, C.aqua), (4.0, C.violet)):
        error = np.array([abs(np.exp(x) - exp_poly(x, k)) for k in n])
        bound = np.array([np.exp(x) * x ** (k + 1) / factorial(k + 1) for k in n])
        keep = error > 2e-15
        ax.semilogy(n[keep], error[keep], "o", ms=5, color=color, label=f"error at x = {x:g}")
        ax.semilogy(n[keep], bound[keep], "-", lw=1.2, color=color)
    ax.set(xticks=range(0, 21, 2), xlabel="degree n", ylabel="absolute error", title="Lines are the remainder bound, dots the true error")
    ax.legend(loc="upper right")
    save(fig, __file__, "taylor_series_remainder.svg")


def radius():
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.3))
    x = np.linspace(-0.95, 2.2, 400)
    ax.plot(x, np.log1p(x), color=C.blue, lw=2.6, label=r"$\ln(1+x)$")
    y = np.linspace(-2, 2, 500)
    bx.plot(y, 1 / (1 + y**2), color=C.blue, lw=2.6, label=r"$1/(1+x^2)$")
    for degree, color in ((4, C.yellow), (10, C.orange), (20, C.violet)):
        p = sum((-1) ** (k + 1) * x**k / k for k in range(1, degree + 1))
        ax.plot(x, np.where(np.abs(p) < 5, p, np.nan), color=color, lw=1.6, label=f"degree {degree}")
        q = sum((-1) ** k * y ** (2 * k) for k in range(degree // 2 + 1))
        bx.plot(y, np.where(np.abs(q) < 5, q, np.nan), color=color, lw=1.6, label=f"degree {degree}")
    ax.axvspan(-1, 1, color=C.light, alpha=0.35, lw=0)
    bx.axvspan(-1, 1, color=C.light, alpha=0.35, lw=0)
    ax.set(xlim=(-1.1, 2.2), ylim=(-3, 3), xlabel="x", ylabel="value", title="A singularity at -1 also stops us at +1")
    bx.set(ylim=(-1.5, 2.6), xlabel="x", title="Smooth everywhere, yet it fails beyond 1")
    ax.legend(loc="upper left")
    bx.legend(loc="upper center")
    fig.tight_layout()
    save(fig, __file__, "taylor_series_radius.svg")


if __name__ == "__main__":
    sine_polynomials()
    remainder()
    radius()
