"""Figures for picards_method.md. Run: python plot_picards_method.py"""

import sys
from math import factorial
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial import Polynomial as P
from scipy.integrate import cumulative_trapezoid

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
from numviz import C, save, use_style

use_style()


def linear_iterates(n):
    """Exact Picard iterates of y' = t + y, y(0) = 1, as polynomials."""
    y = [P([1.0])]
    for _ in range(n):
        y.append(1 + (P([0.0, 1.0]) + y[-1]).integ())
    return y


def exact(t):
    return 2 * np.exp(t) - t - 1


def iterates():
    ys = linear_iterates(12)
    t = np.linspace(0, 3, 300)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    left.plot(t, exact(t), color=C.blue, lw=3)
    left.annotate("exact", (2, exact(2)), xytext=(-8, 4), textcoords="offset points",
                  color=C.blue, ha="right")
    for n in range(6):
        left.plot(t, ys[n](t), color=C.orange, lw=1.8, alpha=0.35 + 0.13 * n)
        left.annotate(f"$y_{n}$", (3, ys[n](3)), xytext=(5, 0), textcoords="offset points",
                      va="center", color=C.orange, fontsize=13)
    left.set(xlabel="time t", ylabel="y", ylim=(0, 37), xlim=(0, 3.15),
             title="Each iterate follows the solution further")
    n = np.arange(13)
    for t0, color in ((0.5, C.orange), (1, C.aqua), (3, C.violet)):
        error = [abs(y(t0) - exact(t0)) for y in ys]
        bound = [t0**k / factorial(k) * (exact(t0) - 1) for k in n]
        right.semilogy(n, error, "o-", ms=5, color=color, label=f"error at t = {t0:g}")
        right.semilogy(n, bound, "--", color=color, lw=1.3, alpha=0.8)
    right.plot([], [], "--", color=C.gray, lw=1.3, label="factorial bound")
    right.set(xlabel="iteration n", ylabel="absolute error",
              title="The factorial wins, even at t = 3")
    right.legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "picard_iterates.svg")


def failures():
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    # y' = y^2, y(0) = 1: polynomial iterates, exact 1 / (1 - t)
    y, t = P([1.0]), np.linspace(0, 1.3, 400)
    for n in range(1, 6):
        y = 1 + (y * y).integ()
        left.plot(t, y(t), color=C.orange, lw=1.8,
                  alpha=0.3 + 0.14 * n, label="iterates 1 to 5" if n == 5 else None)
    s = np.linspace(0, 0.95, 300)
    left.plot(s, 1 / (1 - s), color=C.blue, label="exact 1/(1 − t)")
    left.axvline(1, color=C.red, ls="--", lw=1.5, label="blow-up at t = 1")
    left.set(xlabel="time t", ylabel="y", ylim=(0, 16), title="y′ = y²: nothing to converge to past t = 1")
    left.legend(loc="upper left")
    # y' = sqrt(y), y(0) = 0, from two starting guesses, integrated in closed form
    t = np.linspace(0, 4, 300)
    a, p = 1.0, 1.0
    right.plot(t, a * t**p, color=C.orange, alpha=0.35, lw=1.8)
    right.annotate("$y_0=t$", (4, 4), xytext=(5, 0), textcoords="offset points", va="center",
                   color=C.orange)
    for n in range(1, 6):
        a, p = np.sqrt(a) / (p / 2 + 1), p / 2 + 1
        right.plot(t, a * t**p, color=C.orange, alpha=0.35 + 0.12 * n, lw=1.8,
                   label="iterates from $y_0=t$" if n == 5 else None)
    right.plot(t, t**2 / 4, "--", color=C.blue, label="solution $t^2/4$")
    right.plot(t, 0 * t, color=C.violet, lw=3, label="every iterate from $y_0=0$")
    right.set(xlabel="time t", ylabel="y", xlim=(0, 4.4), ylim=(-0.2, 5.7),
              title="y′ = √y: the answer depends on the guess")
    right.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "picard_failures.svg")


def two_errors():
    """Whole-function Picard with the trapezoidal rule on y' = t + y over [0, 1]."""
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for m, color in ((10, C.orange), (40, C.aqua), (160, C.violet)):
        t = np.linspace(0, 1, m + 1)
        y, errors = np.ones_like(t), []
        for _ in range(15):
            errors.append(np.max(np.abs(y - exact(t))))
            y = 1 + cumulative_trapezoid(t + y, t, initial=0)
        left.semilogy(errors, "o-", ms=5, color=color, label=f"{m} intervals")
    left.set(xlabel="iteration n", ylabel="largest error on [0, 1]",
             title="Whole-function iteration stalls at the grid error")
    left.legend()
    # inner iteration of the first midpoint step for y' = -50 (y - cos t), y(0) = 0
    for h, color in ((0.01, C.orange), (0.036, C.violet), (0.042, C.red)):
        v, change = 0.0, []
        for _ in range(60):
            new = -50 * h * (0.5 * v - np.cos(h / 2))
            change.append(abs(new - v) / abs(new))
            v = new
        change = np.array(change)
        n = np.arange(1, len(change) + 1)[change > 1e-13]
        right.semilogy(n, change[change > 1e-13], "o-", ms=4, color=color,
                       label=f"h = {h}: hL/2 = {25 * h:.2f}")
    right.axhline(1e-6, color=C.gray, ls="--", lw=1.5)
    right.text(60, 1.5e-6, "default tolerance", color=C.gray, ha="right")
    right.set(xlabel="inner iteration", ylabel="relative change",
              title="Inside one step: hL/2 decides")
    right.legend(loc="lower right", bbox_to_anchor=(1, 0.08))
    fig.tight_layout()
    save(fig, __file__, "picard_discrete_errors.svg")


if __name__ == "__main__":
    iterates()
    failures()
    two_errors()
