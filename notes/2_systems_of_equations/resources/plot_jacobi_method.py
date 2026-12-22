"""Figures for jacobi_method.md. Run: python plot_jacobi_method.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import C, save, use_style

jacobi_method = import_module(
    "2_systems_of_equations.jacobi_method.implementation.jacobi_method"
).jacobi_method

use_style()


def iterates(A, b, x0, sweeps):
    """Every iterate. An infinite tolerance makes the implementation stop after one sweep."""
    path = [np.asarray(x0, float)]
    for _ in range(sweeps):
        path.append(jacobi_method(A, b, x0=path[-1], epsilon=np.inf))
    return np.array(path)


def paths():
    A, b = np.array([[2.0, -1.0], [1.0, 3.0]]), np.array([5.0, 7.0])
    exact = np.linalg.solve(A, b)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    cases = (
        (A, b, 7, (-0.5, 5.2), (-0.35, 3.4), r"Dominant order: $\rho=0.41$, spirals in",
         ((6, 5), (6, 5), (6, 5), (4, -14))),
        (A[::-1], b[::-1], 4, (-25, 32), (-30, 30), r"Equations swapped: $\rho=2.45$, spirals out",
         ((-12, -10), (0, -16), (6, 5))),
    )
    for ax, (M, rhs, k, xlim, ylim, title, offsets) in zip(axes, cases):
        path = iterates(M, rhs, [0, 0], k)
        t = np.array(xlim)
        ax.plot(t, 2 * t - 5, color=C.blue, lw=1.4, label="$2x-y=5$")
        ax.plot(t, (7 - t) / 3, color=C.aqua, lw=1.4, label="$x+3y=7$")
        ax.plot(*path.T, "o-", ms=5, lw=1.5, color=C.orange, label="Jacobi iterates")
        for i, (p, offset) in enumerate(zip(path, offsets)):
            ax.annotate(str(i), p, xytext=offset, textcoords="offset points", color=C.ink)
        ax.plot(*exact, "*", ms=13, color=C.ink, zorder=5)
        ax.set(xlim=xlim, ylim=ylim, xlabel="x", ylabel="y", title=title)
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "jacobi_method_paths.svg")


def error_decay():
    dominant = np.array([[2.0, -1.0], [1.0, 3.0]]), np.array([5.0, 7.0])
    n = 10
    rod = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1), np.eye(n)[0]
    spd = 0.9 + 0.1 * np.eye(3), (0.9 + 0.1 * np.eye(3)) @ np.ones(3)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    for (A, b), color, name in zip((dominant, rod, spd), (C.orange, C.violet, C.red),
                                   ("2×2 example", "rod, 10 unknowns", "ones and 0.9s")):
        exact = np.linalg.solve(A, b)
        path = iterates(A, b, np.zeros(len(b)), 40)
        error = np.abs(path - exact).max(axis=1)
        rho = max(abs(np.linalg.eigvals(np.eye(len(b)) - A / np.diag(A)[:, None])))
        k = np.arange(len(error))
        ax.semilogy(k, error[0] * rho**k, "--", lw=1.2, color=C.gray)
        ax.semilogy(k, error, ".", color=color, label=rf"{name}, $\rho={rho:.2f}$")
    ax.set(xlabel="sweep k", ylabel="largest error", ylim=(1e-14, 1e10),
           title="The spectral radius sets the slope")
    ax.legend(loc="lower left")
    save(fig, __file__, "jacobi_method_error_decay.svg")


def travelling_information():
    n = 20
    A = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = 100 * np.eye(n)[0]
    path = iterates(A, b, np.zeros(n), 500)
    x = np.arange(n + 2)
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.plot(x, np.r_[100, np.linalg.solve(A, b), 0], "--", color=C.blue, label="exact")
    for k, alpha in ((5, 0.3), (20, 0.5), (100, 0.75), (500, 1.0)):
        ax.plot(x, np.r_[100, path[k], 0], "o-", ms=4, color=C.orange, alpha=alpha)
        i = {5: 2, 20: 5, 100: 9, 500: 15}[k]
        ax.annotate(f"{k} sweeps", (x[i], path[k][i - 1]), ha="center", va="center",
                    color=C.gray, bbox=dict(fc="white", ec="none", pad=2), zorder=5)
    ax.set(xlabel="grid point", ylabel="temperature", title="Heat creeps along the rod one point per sweep")
    ax.legend(loc="upper right")
    save(fig, __file__, "jacobi_method_rod.svg")


if __name__ == "__main__":
    paths()
    error_decay()
    travelling_information()
