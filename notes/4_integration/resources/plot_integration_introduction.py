"""Figures for integration_introduction.md. Run: python plot_integration_introduction.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "4_integration")]

from midpoint_rule.implementation.midpoint_rule import midpoint_rule
from monte_carlo_integral.implementation.monte_carlo_integral import monte_carlo_integral
from numviz import C, save, use_style
from scipy.special import erf
from simpson.implementation.simpson_rule import simpson_rule
from trapezoid_rule.implementation.trapezoid_rule import trapezoid_rule

use_style()
EXACT = np.sqrt(np.pi) / 2 * erf(1)


def f(x):
    return np.exp(-(x**2))


def four_methods():
    x = np.linspace(0, 1, 300)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True)
    (mid, trap), (simp, mc) = axes

    m = np.array([0.25, 0.75])
    mid.bar(m, f(m), width=0.5, color=C.orange, alpha=0.25, edgecolor=C.orange, lw=1.5)
    mid.plot(m, f(m), "o", color=C.orange, mec="white", ms=9, zorder=4)
    mid.set_title(f"midpoint, 2 samples: {midpoint_rule(f, 0, 1, 2):.4f}")

    node = np.array([0, 0.5, 1])
    trap.fill_between(node, 0, f(node), color=C.aqua, alpha=0.22, lw=0)
    trap.plot(node, f(node), "o-", color=C.aqua, mec="white", ms=9, zorder=4)
    trap.vlines(node, 0, f(node), color=C.aqua, lw=1.5)
    trap.set_title(f"trapezoid, 3 samples: {trapezoid_rule(f, 0, 1, 2):.4f}")

    y = np.polyval(np.polyfit(node, f(node), 2), x)
    simp.fill_between(x, 0, y, color=C.violet, alpha=0.18, lw=0)
    simp.plot(x, y, color=C.violet)
    simp.vlines([0, 1], 0, f(np.array([0, 1])), color=C.violet, lw=1.5)
    simp.plot(node, f(node), "o", color=C.violet, mec="white", ms=9, zorder=4)
    simp.set_title(f"Simpson, 3 samples: {simpson_rule(f, 0, 1, 2):.4f}")

    u = np.random.default_rng(0).uniform(0, 1, 20)
    mean = monte_carlo_integral(f, 0, 1, 20)
    mc.fill_between([0, 1], 0, mean, color=C.yellow, alpha=0.18, lw=0)
    mc.plot([0, 1], [mean, mean], color=C.yellow)
    mc.vlines(u, 0, f(u), color=C.yellow, lw=1)
    mc.plot(u, f(u), "o", color=C.yellow, mec="white", zorder=4)
    mc.set_title(f"Monte Carlo, 20 samples: {mean:.4f}")

    for ax in axes.flat:
        ax.plot(x, f(x), "--", color=C.blue, lw=1.8, zorder=3)
        ax.set(ylim=(0, 1.1), xlim=(-0.03, 1.03))
    for ax in axes[1]:
        ax.set_xlabel("x")
    for ax in axes[:, 0]:
        ax.set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "integration_introduction_methods.svg")


def convergence():
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    count = 4 ** np.arange(1, 9)
    rms = [np.sqrt(np.mean([(monte_carlo_integral(f, 0, 1, int(k), seed=s) - EXACT) ** 2
                            for s in range(50)])) for k in count]
    ax.loglog(count, rms, "^-", ms=5, color=C.yellow, label="Monte Carlo (RMS of 50 runs)")
    n = 2 ** np.arange(1, 14)
    for rule, extra, color, marker, label in (
        (trapezoid_rule, 1, C.aqua, "s", "trapezoid"),
        (midpoint_rule, 0, C.orange, "o", "midpoint"),
        (simpson_rule, 1, C.violet, "D", "Simpson"),
    ):
        err = [abs(EXACT - rule(f, 0, 1, int(k))) for k in n]
        ax.loglog(n + extra, np.maximum(err, 1e-16), marker + "-", ms=5, color=color, label=label)
    ax.set(xlabel="function evaluations", ylabel="absolute error", ylim=(3e-17, 0.5),
           title="Same integral, same budget, very different returns")
    ax.legend(loc="lower left")
    save(fig, __file__, "integration_introduction_convergence.svg")


def smoothness():
    cases = (
        (lambda x: np.exp(-(x**2)), EXACT, C.blue, "o", r"smooth, $e^{-x^2}$: order 4"),
        (lambda x: abs(x - 0.3), 0.29, C.aqua, "s", r"corner, $|x-0.3|$: order 2"),
        (np.sqrt, 2 / 3, C.violet, "D", r"infinite slope, $\sqrt{x}$: order 3/2"),
        (lambda x: float(x > 0.3), 0.7, C.red, "^", r"jump at 0.3: order 1"),
    )
    n = 2 ** np.arange(1, 12)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for g, exact, color, marker, label in cases[::-1]:
        err = [abs(exact - simpson_rule(g, 0, 1, int(k))) for k in n]
        ax.loglog(n, np.maximum(err, 1e-16), marker + "-", ms=5, color=color, label=label)
    ax.set(xlabel="number of subintervals n", ylabel="absolute error", ylim=(3e-17, 1),
           title="Simpson's rule is only as good as the integrand is smooth")
    ax.legend(loc="lower left")
    save(fig, __file__, "integration_introduction_smoothness.svg")


if __name__ == "__main__":
    four_methods()
    convergence()
    smoothness()
