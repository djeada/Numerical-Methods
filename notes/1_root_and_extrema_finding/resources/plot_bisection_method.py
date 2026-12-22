"""Figures for bisection_method.md. Run: python plot_bisection_method.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def f(h):
    """Zero when a ball of radius 1 and relative density 0.6 floats at depth h."""
    return h**3 - 3 * h**2 + 2.4


ROOT = 1.1341378457045364


def bisect(func, a, b, steps):
    """Return the brackets (a, b) and their midpoints, as the repository code visits them."""
    rows = []
    for _ in range(steps):
        c = (a + b) / 2
        rows.append((a, b, c))
        if func(a) * func(c) < 0:
            b = c
        else:
            a = c
    return rows


def brackets():
    rows = bisect(f, 0.0, 2.0, 7)
    x = np.linspace(0, 2, 300)
    fig, (top, bottom) = plt.subplots(
        2, 1, figsize=(7.6, 6), sharex=True, height_ratios=(1.25, 1)
    )
    top.plot(x, f(x), color=C.blue)
    top.axhline(0, color=C.gray, lw=1)
    for k, (_, _, c) in enumerate(rows[:4], 1):
        top.plot([c, c], [0, f(c)], ":", color=C.gray, lw=1.3)
        top.plot(c, f(c), "o", color=C.orange, mec="white")
        top.annotate(f"$c_{k}$", (c, f(c)), xytext=(8, 6), textcoords="offset points",
                     color=C.orange)
    top.set(ylabel="f(h)", title="Each midpoint decides which half to keep")
    for k, (a, b, c) in enumerate(rows, 1):
        bottom.plot([a, b], [k, k], color=C.blue, lw=7, alpha=0.35, solid_capstyle="butt")
        bottom.plot(c, k, "o", color=C.orange, mec="white")
    bottom.axvline(ROOT, ls="--", color=C.gray, lw=1.3)
    bottom.text(ROOT + 0.02, 7.55, "root 1.1341", color=C.gray, va="center")
    bottom.set(xlabel="depth h", ylabel="step k", yticks=range(1, 8), ylim=(8, 0.4))
    fig.tight_layout()
    save(fig, __file__, "bisection_brackets.svg")


def error():
    rows = bisect(f, 0.0, 2.0, 30)
    k = np.arange(1, 31)
    err = [abs(c - ROOT) for _, _, c in rows]
    fig, ax = plt.subplots()
    ax.semilogy(k, 2 / 2.0**k, "--", color=C.gray, label=r"guaranteed bound $2/2^k$")
    ax.semilogy(k, err, "o-", ms=5, lw=1.3, color=C.orange, label="actual error of midpoint")
    ax.set(xlabel="midpoints evaluated, k", ylabel=r"$|c_k-\alpha|$",
           title="The error wanders, but never above the bound")
    ax.legend()
    save(fig, __file__, "bisection_error.svg")


def pitfalls():
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.7))
    x = np.linspace(-1, 2, 601)
    y = 1 / np.where(np.abs(x) < 1e-9, np.nan, x)
    y[np.abs(y) > 12] = np.nan
    axes[0].plot(x, y, color=C.blue)
    axes[0].plot(0, 0, "X", color=C.red, ms=10)
    axes[0].annotate("returned point:\na pole, not a root", (0, 0), xytext=(0.5, -7),
                     color=C.red, arrowprops=dict(arrowstyle="->", color=C.red))
    axes[0].set(title="1/x: false alarm", ylim=(-10, 10))
    x = np.linspace(0, 2, 200)
    axes[1].plot(x, (x - 1) ** 2, color=C.blue)
    axes[1].plot([0, 2], [1, 1], "o", color=C.red)
    axes[1].text(1, 0.93, "both ends positive:\nValueError", color=C.red, ha="center", va="top")
    axes[1].set(title=r"$(x-1)^2$: root not seen", ylim=(-0.1, 1.2))
    x = np.linspace(0.4, 1.6, 300)
    axes[2].plot(x, (x - 1) ** 9 * 1e3, color=C.blue)
    axes[2].plot(1.125, 0, "X", color=C.red, ms=10)
    axes[2].plot(1, 0, "o", color=C.ink)
    axes[2].annotate("$f<10^{-8}$ here", (1.125, 0), xytext=(1.0, -4.5), color=C.red,
                     arrowprops=dict(arrowstyle="->", color=C.red))
    axes[2].annotate("root", (1, 0), xytext=(0.85, 3), color=C.ink,
                     arrowprops=dict(arrowstyle="->", color=C.ink))
    axes[2].set(title=r"$(x-1)^9$: small value, far off", ylabel=r"$10^3 f(x)$")
    for ax in axes:
        ax.axhline(0, color=C.gray, lw=1)
        ax.set_xlabel("x")
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "bisection_pitfalls.svg")


if __name__ == "__main__":
    brackets()
    error()
    pitfalls()
