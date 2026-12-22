"""Figures for global_optimization.md. Run: python plot_global_optimization.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from global_optimization.implementation.global_optimization import genetic_algorithm, grid_search, simulated_annealing
from local_optimization.implementation.local_optimization import bfgs
from numviz import BLUES, C, save, use_style

use_style()

CENTRE = np.array([1.7, -2.3, 0.6, -3.1, 2.4, -0.9])
LIMIT = 5.12


class Rastrigin:
    """Shifted Rastrigin function that counts evaluations of itself and its gradient."""

    def __init__(self, n):
        self.c, self.calls = CENTRE[:n], 0

    def __call__(self, x):
        self.calls += 1
        u = x - self.c
        return float(np.sum(u**2 + 10 - 10 * np.cos(2 * np.pi * u)))

    def grad(self, x):
        self.calls += 1
        u = x - self.c
        return 2 * u + 20 * np.pi * np.sin(2 * np.pi * u)


def polish(f, x):
    """BFGS from x; infinity if it leaves the box or fails."""
    try:
        y = bfgs(f, f.grad, x, tol=1e-4)
    except ValueError:
        return np.inf
    return f(y) if np.all(np.abs(y) <= LIMIT) else np.inf


def grid(n, budget, seed):
    return grid_search(Rastrigin(n), [(-LIMIT, LIMIT)] * n, int(budget ** (1 / n) + 1e-9))[1]


def random_search(n, budget, seed):
    f = Rastrigin(n)
    return min(f(x) for x in np.random.default_rng(seed).uniform(-LIMIT, LIMIT, (budget, n)))


def multistart(n, budget, seed):
    f, rng, best = Rastrigin(n), np.random.default_rng(seed), np.inf
    while f.calls < budget:
        best = min(best, polish(f, rng.uniform(-LIMIT, LIMIT, n)))
    return best


def annealing(n, budget, seed):
    x0 = np.random.default_rng(seed).uniform(-LIMIT, LIMIT, n)
    return simulated_annealing(Rastrigin(n), [(-LIMIT, LIMIT)] * n, x0, 10, 1e-3 ** (1 / budget), 0.5, budget - 1, seed)[1]


def genetic(n, budget, seed):
    return genetic_algorithm(Rastrigin(n), [(-LIMIT, LIMIT)] * n, 50, budget // 50 - 1, seed=seed)[1]


def annealing_then_bfgs(n, budget, seed):
    f = Rastrigin(n)
    x0 = np.random.default_rng(seed).uniform(-LIMIT, LIMIT, n)
    x, v = simulated_annealing(f, [(-LIMIT, LIMIT)] * n, x0, 10, 1e-3 ** (1 / budget), 0.5, budget - 100, seed)
    return min(v, polish(f, x))


def landscape():
    t = np.linspace(-LIMIT, LIMIT, 300)
    X, Y = np.meshgrid(t, t)
    Z = sum((U - c) ** 2 + 10 - 10 * np.cos(2 * np.pi * (U - c)) for U, c in ((X, 1.7), (Y, -2.3)))
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.6), width_ratios=(1.35, 1))
    axes[0].plot(t, (t - 1.7) ** 2 + 10 - 10 * np.cos(2 * np.pi * (t - 1.7)), color=C.blue)
    axes[0].plot(1.7, 0, "*", color=C.ink, ms=14)
    axes[0].set(xlabel="x", ylabel="f(x)", title="One variable: ten valleys, one is lowest")
    im = axes[1].contourf(X, Y, Z, levels=14, cmap=BLUES)
    axes[1].plot(1.7, -2.3, "*", color=C.orange, ms=15, mec="white")
    axes[1].set(xlabel="$x_1$", ylabel="$x_2$", aspect="equal", title="Two variables: about a hundred")
    axes[1].grid(False)
    fig.colorbar(im, ax=axes[1], label="f")
    fig.tight_layout()
    save(fig, __file__, "global_landscape.png")


def comparison():
    methods = [("grid", grid), ("random\nsearch", random_search), ("multi-start\nBFGS", multistart),
               ("simulated\nannealing", annealing), ("genetic\nalgorithm", genetic), ("annealing,\nthen BFGS", annealing_then_bfgs)]
    jitter = np.random.default_rng(0)
    fig, ax = plt.subplots(figsize=(9.2, 4.9))
    for i, (name, method) in enumerate(methods):
        v = np.array([method(2, 2000, s) for s in range(1 if name == "grid" else 200)])
        print(name.replace("\n", " "), np.mean(v < 0.5), np.median(v))
        ax.semilogy(i + jitter.uniform(-0.28, 0.28, v.size) * (v.size > 1), np.maximum(v, 1e-8), "o",
                    color=C.orange, ms=3.5 if v.size > 1 else 7, alpha=0.5 if v.size > 1 else 1, mec="none")
        ax.plot([i - 0.33, i + 0.33], [max(np.median(v), 1e-8)] * 2, color=C.ink)
        ax.text(i, 14, f"{np.mean(v < 0.5):.0%}", ha="center")
    ax.text(-0.4, 60, "runs that found the right valley:", color=C.gray)
    ax.set_xticks(range(6), [m[0] for m in methods])
    ax.set(ylim=(5e-9, 200), ylabel="best value found (cut off at $10^{-8}$)", title="200 runs each, 2,000 evaluations per run")
    save(fig, __file__, "global_comparison.svg")


def dimensions():
    ns = np.arange(1, 7)
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for name, method, color in (("grid", grid, C.gray), ("multi-start BFGS", multistart, C.aqua),
                                ("simulated annealing", annealing, C.violet), ("genetic algorithm", genetic, C.orange)):
        med = [np.median([method(n, 5000, s) for s in range(1 if name == "grid" else 28)]) for n in ns]
        print(name, np.round(med, 3))
        ax.plot(ns, med, "o-", color=color, label=name)
    ax.set(xlabel="number of variables", ylabel="median best value", title="With 5,000 evaluations, every method fades with dimension")
    ax.legend()
    save(fig, __file__, "global_dimension.svg")


if __name__ == "__main__":
    landscape()
    comparison()
    dimensions()
