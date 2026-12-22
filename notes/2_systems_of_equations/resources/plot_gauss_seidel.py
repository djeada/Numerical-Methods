"""Figures for gauss_seidel.md. Run: python plot_gauss_seidel.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import BLUES, C, save, use_style

SYSTEMS = "2_systems_of_equations"
jacobi_method = import_module(f"{SYSTEMS}.jacobi_method.implementation.jacobi_method").jacobi_method
gauss_seidel = import_module(f"{SYSTEMS}.gauss_seidel.implementation.gauss_seidel").gauss_seidel

use_style()


def iterates(method, A, b, x0, sweeps):
    """Every iterate. An infinite tolerance makes the implementations stop after one sweep."""
    path = [np.asarray(x0, float)]
    for _ in range(sweeps):
        path.append(method(A, b, x0=path[-1], epsilon=np.inf))
    return np.array(path)


def staircase(path):
    """Insert the half-updated point (new x, old y) between consecutive 2-D iterates."""
    corners = [path[0]]
    for old, new in zip(path, path[1:]):
        corners += [[new[0], old[1]], new]
    return np.array(corners)


def path_in_plane():
    A, b = np.array([[5.0, -1.0], [7.0, 8.0]]), np.array([6.0, 20.0])
    exact = np.linalg.solve(A, b)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    t = np.array([-0.2, 2.6])
    for ax, method in zip(axes, (gauss_seidel, jacobi_method)):
        path = iterates(method, A, b, [0, 0], 4)
        gs = method is gauss_seidel
        line = staircase(path) if gs else path
        color = C.orange if gs else C.aqua
        ax.plot(t, 5 * t - 6, color=C.blue, lw=1.4, label="$5x-y=6$")
        ax.plot(t, (20 - 7 * t) / 8, color=C.violet, lw=1.4, label="$7x+8y=20$")
        ax.plot(*line.T, "-", lw=1.6, color=color)
        ax.plot(*path.T, "o", ms=6, color=color, label="after each full sweep")
        for i, p in enumerate(path[:3]):
            ax.annotate(str(i), p, xytext=(7, 4), textcoords="offset points", color=C.ink)
        ax.plot(*exact, "*", ms=12, color=C.ink, zorder=5)
        ax.set(xlim=(-0.2, 2.2), ylim=(-0.2, 3.9), xlabel="x",
               title="Gauss-Seidel: land on a line at every step" if gs
               else "Jacobi: both coordinates jump at once")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "gauss_seidel_path.svg")


def energy_descent():
    A, b = np.array([[3.0, 2.0], [2.0, 3.0]]), np.array([5.0, 5.0])
    x, y = np.meshgrid(np.linspace(-2.5, 3, 200), np.linspace(-1, 4.6, 200))
    phi = 0.5 * (A[0, 0] * x**2 + 2 * A[0, 1] * x * y + A[1, 1] * y**2) - b[0] * x - b[1] * y
    path = iterates(gauss_seidel, A, b, [-2, -0.5], 7)
    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    ax.contour(x, y, phi, levels=-5 + np.array([0.05, 0.3, 1, 2.5, 5, 9, 15, 24]), cmap=BLUES.reversed(), linewidths=1.2)
    ax.plot(*staircase(path).T, "o-", ms=5, lw=1.8, color=C.orange, label="Gauss-Seidel, one coordinate at a time")
    ax.plot(1, 1, "*", ms=13, color=C.ink, label="minimum = solution of Ax = b")
    ax.set(xlabel="$x_1$", ylabel="$x_2$", aspect="equal", ylim=(-1, 4.6),
           title="Each update walks to the lowest point along one axis")
    ax.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    ax.grid(False)
    save(fig, __file__, "gauss_seidel_energy.svg")


def three_races():
    n = 20
    rod = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    spd = 0.9 + 0.1 * np.eye(3)
    odd = np.array([[1.0, 2, -2], [1, 1, 1], [2, 2, 1]])
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 4.0))
    cases = ((rod, 600, "Rod: about twice as fast"), (spd, 25, "SPD: only Gauss-Seidel works"),
             (odd, 12, "Odd matrix: only Jacobi works"))
    for ax, (A, sweeps, title) in zip(axes, cases):
        for method, color, name in ((jacobi_method, C.aqua, "Jacobi"), (gauss_seidel, C.orange, "Gauss-Seidel")):
            b = A @ np.ones(len(A))
            error = np.abs(iterates(method, A, b, np.zeros(len(A)), sweeps) - 1).max(axis=1)
            shown = error > 0
            ax.semilogy(np.flatnonzero(shown), error[shown], color=color, label=name)
            if not shown.all():
                ax.annotate("exact after\n3 sweeps", (2, error[2]), xytext=(3.2, 1.5), color=color)
        ax.set(xlabel="sweep", title=title)
    axes[0].set_ylabel("largest error")
    axes[0].legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "gauss_seidel_three_races.svg")


if __name__ == "__main__":
    path_in_plane()
    energy_descent()
    three_races()
