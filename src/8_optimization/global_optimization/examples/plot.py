"""Where three global methods spend the same number of evaluations.

A grid spreads its points evenly, while annealing and the genetic algorithm
gather in the promising region. Run from any folder: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.global_optimization import genetic_algorithm, grid_search, simulated_annealing
from numviz import C, use_style

BOX = [(-5.12, 5.12)] * 2
CENTRE = np.array([1.7, -2.3])


def rastrigin(x):
    """Rippled bowl whose lowest valley, f = 0, is at CENTRE."""
    u = x - CENTRE
    return u @ u + 10 * (u.size - np.cos(2 * np.pi * u).sum())


def main():
    use_style()
    t = np.linspace(*BOX[0], 200)
    background = np.array([[rastrigin(np.array([a, b])) for a in t] for b in t])
    methods = {
        "Grid": lambda f: grid_search(f, BOX, n_points=31),
        "Simulated annealing": lambda f: simulated_annealing(f, BOX, max_iterations=920, seed=1),
        "Genetic algorithm": lambda f: genetic_algorithm(f, BOX, pop_size=40, n_generations=23, seed=1),
    }
    fig, axes = plt.subplots(1, 3, figsize=(12.6, 4.7), sharey=True)
    for ax, (name, solve) in zip(axes, methods.items()):
        seen = []

        def recorded(x):
            seen.append(x.copy())
            return rastrigin(x)

        best, value = solve(recorded)
        print(f"{name:20s} {len(seen)} evaluations, best f = {value:.3f} at {best.round(2)}")
        ax.contourf(t, t, background, levels=12, cmap="Greys", alpha=0.45)
        ax.plot(*np.array(seen).T, "o", color=C.orange, ms=2.5, alpha=0.7, mec="none")
        ax.plot(*CENTRE, "*", color=C.ink, ms=14, mfc="none", mew=1.5)
        ax.set(xlabel="$x_1$", aspect="equal", title=f"{name}: best f = {value:.3f}")
        ax.grid(False)
    axes[0].set_ylabel("$x_2$")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
