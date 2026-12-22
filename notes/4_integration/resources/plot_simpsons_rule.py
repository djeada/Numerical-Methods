"""Figures for simpsons_rule.md. Run: python plot_simpsons_rule.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "4_integration")]

from midpoint_rule.implementation.midpoint_rule import midpoint_rule
from numviz import C, save, use_style
from simpson.implementation.simpson_rule import simpson_rule
from trapezoid_rule.implementation.trapezoid_rule import trapezoid_rule

use_style()


def parabola(f, a, b, x):
    m, h = (a + b) / 2, (b - a) / 2
    t = (x - m) / h
    return f(a) * t * (t - 1) / 2 + f(m) * (1 - t**2) + f(b) * t * (t + 1) / 2


def parabolas():
    def f(x):
        return x * np.sin(x)

    x = np.linspace(0, np.pi, 400)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, n in zip(axes, (2, 4)):
        node = np.linspace(0, np.pi, n + 1)
        for a, b in zip(node[:-1:2], node[2::2]):
            s = np.linspace(a, b, 200)
            y = parabola(f, a, b, s)
            ax.fill_between(s, 0, y, color=C.orange, alpha=0.18, lw=0)
            ax.plot(s, y, color=C.orange, label="parabola" if a == 0 else None)
            ax.vlines([a, b], 0, [f(a), f(b)], color=C.orange, lw=1.2)
        ax.plot(x, f(x), "--", color=C.blue, label=r"$x\,\sin x$")
        ax.plot(node, f(node), "o", color=C.orange, mec="white", ms=8)
        ax.set_title(f"n = {n}: {simpson_rule(f, 0, np.pi, n):.4f}, exact 3.1416")
        ax.set(xlabel="x", ylim=(-0.05, 2.15), xticks=np.pi * np.arange(5) / 4,
               xticklabels=["0", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "simpsons_rule_parabolas.svg")


def cubic():
    def f(x):
        return x**3 + x**2 - x

    x = np.linspace(-1.5, 1.5, 400)
    p = parabola(f, -1.5, 1.5, x)
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    ax.plot(x, f(x), color=C.blue, label="$x^3+x^2-x$")
    ax.plot(x, p, color=C.orange, label="Simpson parabola")
    left = x <= 0
    ax.fill_between(x[left], p[left], f(x)[left], color=C.aqua, alpha=0.35, lw=0)
    ax.fill_between(x[~left], p[~left], f(x)[~left], color=C.red, alpha=0.35, lw=0)
    ax.text(-0.8, 0.3, "+", color=C.green, fontsize=20, ha="center", va="center")
    ax.text(0.8, 0.95, "\N{MINUS SIGN}", color=C.red, fontsize=20, ha="center", va="center")
    nodes = np.array([-1.5, 0, 1.5])
    ax.plot(nodes, f(nodes), "o", color=C.orange, mec="white", ms=9)
    ax.set(xlabel="x", ylabel="f(x)", title="The two lobes cancel, so cubics are integrated exactly")
    ax.legend(loc="upper left")
    save(fig, __file__, "simpsons_rule_cubic.svg")


def convergence():
    n = 2 ** np.arange(1, 14)

    def f(x):
        return 1 / x

    fig, ax = plt.subplots(figsize=(7.4, 4.7))
    for rule, color, marker, label in (
        (trapezoid_rule, C.aqua, "s", "trapezoid: order 2"),
        (midpoint_rule, C.violet, "D", "midpoint: order 2"),
        (simpson_rule, C.orange, "o", "Simpson: order 4"),
    ):
        err = [abs(np.log(2) - rule(f, 1, 2, k)) for k in n]
        ax.loglog(n, np.maximum(err, 1e-17), marker + "-", ms=5, color=color, label=label)
    ax.axhline(1.1e-16, color=C.gray, ls=":", lw=1.5)
    ax.text(2, 1.8e-16, "rounding level", color=C.gray)
    ax.set(xlabel="number of subintervals n", ylabel="absolute error", ylim=(2e-17, 0.3),
           title="1/x on [1, 2]: doubling n divides Simpson's error by 16")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 0.14))
    save(fig, __file__, "simpsons_rule_convergence.svg")


def limits():
    n = 2 ** np.arange(1, 11)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    def kink(x):
        return np.abs(x - 0.3)

    def wave(x):
        return np.exp(np.cos(x))

    exact = 7.954926521012845
    for rule, color, marker, label in ((trapezoid_rule, C.aqua, "s", "trapezoid"),
                                       (simpson_rule, C.orange, "o", "Simpson")):
        axes[0].loglog(n, [abs(0.29 - rule(kink, 0, 1, k)) for k in n], marker + "-", ms=5,
                       color=color, label=label)
        m = np.arange(2, 21, 2)
        err = [abs(exact - rule(wave, 0, 2 * np.pi, k)) for k in m]
        axes[1].semilogy(m, np.maximum(err, 1e-15), marker + "-", ms=5, color=color, label=label)
    axes[0].set(title="$|x-0.3|$: both are order 2", xlabel="number of subintervals n",
                ylabel="absolute error")
    axes[1].set(title=r"$e^{\cos x}$ over a period: Simpson is worse",
                xlabel="number of subintervals n", xticks=m[::2])
    for ax in axes:
        ax.legend(loc="lower left" if ax is axes[0] else "upper right")
    fig.tight_layout()
    save(fig, __file__, "simpsons_rule_limits.svg")


if __name__ == "__main__":
    parabolas()
    cubic()
    convergence()
    limits()
