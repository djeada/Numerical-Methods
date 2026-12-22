"""Figures for genetic_algorithms.md. Run: python plot_genetic_algorithms.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from global_optimization.implementation.global_optimization import genetic_algorithm
from numviz import C, save, use_style

use_style()

BOX = [(-5.12, 5.12)] * 2


def rastrigin(centre):
    centre = np.asarray(centre, dtype=float)

    def f(x):
        u = x - centre
        return float(u @ u + 10 * (u.size - np.cos(2 * np.pi * u).sum()))

    return f


def populations(mutation, seed, generations=39, size=50):
    """All populations of a run, recorded through the objective calls."""
    seen, f = [], rastrigin((1.7, -2.3))
    genetic_algorithm(lambda x: (seen.append(x.copy()), f(x))[1], BOX, size, generations, mutation, 0.7, seed)
    return np.array(seen).reshape(generations + 1, size, 2)


def evolution():
    pops = populations(0.1, 1)
    f = rastrigin((1.7, -2.3))
    t = np.linspace(-5.12, 5.12, 200)
    Z = np.array([[f(np.array([a, b])) for a in t] for b in t])
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.7), sharey=True)
    for ax, g in zip(axes, (0, 3, 10, 39)):
        ax.contourf(t, t, Z, levels=12, cmap="Greys", alpha=0.45)
        ax.plot(*pops[g].T, "o", color=C.orange, ms=5, mec="white", mew=0.5)
        ax.plot(1.7, -2.3, "*", color=C.ink, ms=12, mfc="none", mew=1.5)
        ax.set(title=f"generation {g}", xlabel="$x_1$", aspect="equal", xlim=(-5.12, 5.12), ylim=(-5.12, 5.12))
        ax.grid(False)
    axes[0].set_ylabel("$x_2$")
    fig.tight_layout()
    save(fig, __file__, "genetic_population.png")


def diversity():
    fig, ax = plt.subplots(figsize=(7.6, 4.5))
    for m, color in ((0.0, C.red), (0.1, C.orange), (1.0, C.violet)):
        spread = np.mean([populations(m, s).std(axis=1).mean(axis=1) for s in range(30)], axis=0)
        print("spread", m, spread[[0, 1, 5, 10, 39]])
        ax.semilogy(np.maximum(spread, 1e-9), color=color, label=f"mutation rate {m:g}")
    ax.set(xlabel="generation", ylabel="spread of the population", title="Without mutation the population collapses")
    ax.legend(loc="lower left")
    save(fig, __file__, "genetic_diversity.svg")


def distributions():
    f = rastrigin((1.7, -2.3))
    rates = (0, 0.02, 0.1, 0.3, 1)
    fig, ax = plt.subplots(figsize=(7.8, 4.6))
    jitter = np.random.default_rng(0)
    for i, m in enumerate(rates):
        best = np.array([genetic_algorithm(f, BOX, 50, 39, m, 0.7, s)[1] for s in range(200)])
        print("mutation", m, np.mean(best < 0.5), np.median(best))
        ax.semilogy(i + jitter.uniform(-0.28, 0.28, 200), np.maximum(best, 1e-6), "o", color=C.orange, ms=3.5, alpha=0.5, mec="none")
        ax.plot([i - 0.33, i + 0.33], [np.median(best)] * 2, color=C.ink)
        ax.text(i, 8, f"{np.mean(best < 0.5):.0%}", ha="center")
    ax.text(-0.45, 25, "runs that found the right valley:", color=C.gray)
    ax.set_xticks(range(5), [str(r) for r in rates])
    ax.set(xlabel="mutation rate per gene", ylabel="best value found (black: median)", ylim=(1e-6, 70),
           title="200 runs each: some mutation helps, too much hurts")
    save(fig, __file__, "genetic_mutation_rates.svg")


if __name__ == "__main__":
    evolution()
    diversity()
    distributions()
