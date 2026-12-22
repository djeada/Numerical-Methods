"""Figures for monte_carlo.md. Run: python plot_monte_carlo.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "4_integration")]

from midpoint_rule.implementation.midpoint_rule import midpoint_rule_multidim
from monte_carlo_integral.implementation.monte_carlo_integral import monte_carlo_integral
from numviz import C, save, use_style
from scipy.special import erf

use_style()
EXACT = np.log(2)
SIGMA = np.sqrt(0.5 - EXACT**2)  # standard deviation of 1/X for X uniform on [1, 2]


def f(x):
    return 1 / x


def samples():
    x = np.linspace(1, 2, 300)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, n in zip(axes, (8, 100)):
        u = np.random.default_rng(0).uniform(1, 2, n)  # the implementation's own samples
        mean = monte_carlo_integral(f, 1, 2, n)
        ax.vlines(u, 0, f(u), color=C.orange, alpha=0.9 if n == 8 else 0.35, lw=1.3)
        ax.plot(x, f(x), color=C.blue)
        ax.plot(u, f(u), "o", color=C.orange, mec="white", ms=8 if n == 8 else 5)
        ax.plot([1, 2], [mean, mean], "--", color=C.ink, lw=1.8)
        ax.text(2.02, mean, "average\nheight", va="center", fontsize=10)
        ax.set_title(f"N = {n}: estimate {mean:.4f}, exact {EXACT:.4f}")
        ax.set(xlabel="x", ylim=(0, 1.08), xlim=(0.97, 2.2), xticks=[1, 1.25, 1.5, 1.75, 2])
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "monte_carlo_samples.svg")


def running():
    n = np.arange(1, 10001)
    pick = np.unique(np.geomspace(1, 10000, 400).astype(int)) - 1
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    band = 1.96 * SIGMA / np.sqrt(n[pick])
    ax.fill_between(n[pick], EXACT - band, EXACT + band, color=C.light, alpha=0.7, lw=0,
                    label=r"$\pm 1.96\,V\sigma/\sqrt{N}$")
    for seed in range(5):
        u = np.random.default_rng(seed).uniform(1, 2, n.size)
        ax.plot(n[pick], (np.cumsum(f(u)) / n)[pick], color=C.orange, alpha=0.75, lw=1.3,
                label="five runs" if seed == 0 else None)
    ax.axhline(EXACT, color=C.blue, label=r"exact, $\ln 2$")
    ax.set(xscale="log", ylim=(0.5, 0.95), xlim=(1, 10000), xlabel="number of samples N",
           ylabel="estimate", title="Runs wander, but inside a funnel that narrows")
    ax.legend(loc="upper right")
    save(fig, __file__, "monte_carlo_running.svg")


def intervals():
    n, runs = 100, 100
    fig, ax = plt.subplots(figsize=(9, 4.4))
    missed = 0
    for seed in range(runs):
        y = f(np.random.default_rng(seed).uniform(1, 2, n))
        mean, half = y.mean(), 1.96 * y.std(ddof=1) / np.sqrt(n)
        bad = abs(mean - EXACT) > half
        missed += bad
        color = C.red if bad else C.orange
        ax.plot([seed, seed], [mean - half, mean + half], color=color, lw=2 if bad else 1.3,
                alpha=1 if bad else 0.6)
        ax.plot(seed, mean, "o", color=color, ms=3)
    ax.axhline(EXACT, color=C.blue, lw=1.5)
    ax.text(102, EXACT + 0.001, r"$\ln 2$", color=C.blue, va="bottom", fontsize=12)
    ax.set(xlabel="run (seed)", ylabel="estimate and 95% interval", xlim=(-2, 107),
           title=f"{runs - missed} of {runs} intervals contain the exact value")
    save(fig, __file__, "monte_carlo_intervals.svg")


def g(x):
    return np.exp(-np.sum(np.atleast_2d(x) ** 2, axis=1))


def dimension():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    grids = {2: 2 ** np.arange(1, 11), 8: np.arange(1, 6)}
    for ax, (d, n) in zip(axes, grids.items()):
        exact = (np.sqrt(np.pi) / 2 * erf(1)) ** d
        grid = [abs(midpoint_rule_multidim(g, [(0, 1)] * d, k) / exact - 1) for k in n]
        count = 4 ** np.arange(1, 10)
        rms = []
        for size in count:
            rng = np.random.default_rng(0)
            est = [g(rng.uniform(0, 1, (size, d))).mean() for _ in range(40)]
            rms.append(np.sqrt(np.mean((np.array(est) / exact - 1) ** 2)))
        ax.loglog(n.astype(float) ** d, grid, "s-", color=C.aqua, ms=5, label="midpoint grid")
        ax.loglog(count, rms, "o-", color=C.orange, ms=5, label="Monte Carlo (RMS of 40 runs)")
        ax.set(xlabel="function evaluations", title=f"dimension {d}")
        ax.legend(loc="lower left")
    axes[0].set_ylabel("relative error")
    fig.tight_layout()
    save(fig, __file__, "monte_carlo_dimension.svg")


if __name__ == "__main__":
    samples()
    running()
    intervals()
    dimension()
