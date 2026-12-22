"""Figures for midpoint_rule.md. Run: python plot_midpoint_rule.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "4_integration")]

from midpoint_rule.implementation.midpoint_rule import midpoint_rule
from numviz import C, save, use_style

use_style()


def f(x):
    return 1 / x


def rectangles():
    x = np.linspace(0.93, 2.07, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.7), sharey=True)
    for ax, n in zip(axes, (1, 2, 4)):
        h = 1 / n
        mid = 1 + h * (np.arange(n) + 0.5)
        ax.bar(mid, f(mid), width=h, color=C.orange, alpha=0.22, edgecolor=C.orange, lw=1.5)
        ax.plot(x, f(x), color=C.blue, label="$1/x$")
        ax.plot(mid, f(mid), "o", color=C.orange, mec="white", label="sample")
        ax.set_title(f"n = {n}: {midpoint_rule(f, 1, 2, n):.4f}")
        ax.set(xlabel="x", ylim=(0, 1.15), xticks=[1, 1.25, 1.5, 1.75, 2])
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="lower left", frameon=True, facecolor="white", edgecolor="none")
    fig.tight_layout()
    save(fig, __file__, "midpoint_rule_rectangles.svg")


def tangent():
    # One wide panel of 1/x, so that the gap is visible.
    a, b = 0.5, 2.0
    m = (a + b) / 2
    x = np.linspace(a, b, 300)
    line = f(m) - (x - m) / m**2
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1), sharey=True)
    axes[0].fill_between(x, 0, f(m), color=C.orange, alpha=0.22)
    axes[0].plot([a, a, b, b], [0, f(m), f(m), 0], color=C.orange)
    axes[0].set_title("The midpoint rectangle ...")
    axes[1].fill_between(x, 0, line, color=C.orange, alpha=0.22)
    axes[1].plot([a, a, b, b], [0, line[0], line[-1], 0], color=C.orange)
    axes[1].fill_between(x, line, f(x), color=C.red, alpha=0.4, lw=0)
    axes[1].annotate("missed area", (0.56, 1.55), xytext=(0.85, 1.72), color=C.red,
                     arrowprops=dict(arrowstyle="->", color=C.red))
    axes[1].set_title("... has the area under the tangent")
    for ax in axes:
        ax.plot(x, f(x), color=C.blue)
        ax.plot(m, f(m), "o", color=C.orange, mec="white")
        ax.set(xlabel="x", ylim=(0, 2.05), xticks=[a, m, b], xticklabels=["a", "m", "b"])
    axes[0].text(0.63, 1.62, "f", color=C.blue, fontsize=13)
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "midpoint_rule_tangent.svg")


def convergence():
    n = 2 ** np.arange(0, 13)
    h = 1 / n
    smooth = [abs(np.log(2) - midpoint_rule(f, 1, 2, k)) for k in n]
    singular = [abs(2 - midpoint_rule(lambda x: x**-0.5, 0, 1, k)) for k in n]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(h, singular, "s-", color=C.red, ms=5, label=r"$1/\sqrt{x}$ on [0, 1]: order 1/2")
    ax.loglog(h, smooth, "o-", color=C.orange, ms=5, label=r"$1/x$ on [1, 2]: order 2")
    ax.loglog(h, h**2 / 24 * 0.75, "--", color=C.gray, lw=1.5, label=r"theory  $h^2/32$")
    ax.set(xlabel="panel width h", ylabel="absolute error",
           title="A singular endpoint ruins the convergence order")
    ax.legend(loc="lower right")
    save(fig, __file__, "midpoint_rule_convergence.svg")


def aliasing():
    def g(x):
        return 1 + np.cos(8 * np.pi * x)

    x = np.linspace(0, 1, 800)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.5), sharey=True)
    for ax, n in zip(axes, (2, 4, 8)):
        mid = (np.arange(n) + 0.5) / n
        ax.bar(mid, g(mid), width=1 / n, color=C.orange, alpha=0.22, edgecolor=C.orange, lw=1.5)
        ax.plot(x, g(x), color=C.blue, lw=1.5)
        ax.plot(mid, g(mid), "o", color=C.orange, mec="white", clip_on=False, zorder=5)
        ax.set_title(f"n = {n}: estimate {midpoint_rule(g, 0, 1, n):.0f}, exact 1")
        ax.set(xlabel="x", ylim=(0, 2.15))
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "midpoint_rule_aliasing.svg")


if __name__ == "__main__":
    rectangles()
    tangent()
    convergence()
    aliasing()
