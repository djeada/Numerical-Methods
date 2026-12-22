"""Figures for gaussian_elimination.md. Run: python plot_gaussian_elimination.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import BLUES, C, save, use_style

gaussian_elimination = import_module(
    "2_systems_of_equations.gaussian_elimination.implementation.gaussian_elimination"
).gaussian_elimination

use_style()


def without_pivoting(A, b):
    """Textbook elimination in the given row order; returns x and every stage."""
    M = np.column_stack([A, b]).astype(float)
    n = len(b)
    stages = [M.copy()]
    for k in range(n - 1):
        for i in range(k + 1, n):
            m = M[i, k] / M[k, k]
            M[i, k] = 0.0
            M[i, k + 1 :] -= m * M[k, k + 1 :]
        stages.append(M.copy())
    x = np.zeros(n)
    for i in reversed(range(n)):
        x[i] = (M[i, -1] - M[i, i + 1 : n] @ x[i + 1 :]) / M[i, i]
    return x, stages


def rotating_line():
    A, b = np.array([[2.0, 1.0], [1.0, 3.0]]), np.array([5.0, 5.0])
    x = np.linspace(-0.5, 4.5, 2)
    solution = gaussian_elimination(A, b)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    titles = ("Original equations", "Halfway: subtract 0.25 R1", "Done: subtract 0.5 R1")
    for ax, m, title in zip(axes, (0.0, 0.25, 0.5), titles):
        row, rhs = A[1] - m * A[0], b[1] - m * b[0]
        ax.plot(x, (b[0] - A[0, 0] * x) / A[0, 1], color=C.blue, label="row 1")
        if m:
            ax.plot(x, (b[1] - A[1, 0] * x) / A[1, 1], "--", color=C.light, label="old row 2")
        ax.plot(x, (rhs - row[0] * x) / row[1], color=C.orange, label="row 2")
        ax.plot(*solution, "o", color=C.ink, zorder=5)
        ax.set(xlim=(-0.5, 4.5), ylim=(-0.7, 3.6), xlabel="$x_1$", title=title)
    axes[0].set_ylabel("$x_2$")
    axes[0].annotate("solution (2, 1)", solution, xytext=(2.5, 1.7), color=C.gray)
    axes[1].legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "gaussian_elimination_rotating_line.svg")


def shrinking_block():
    rng = np.random.default_rng(3)
    n = 8
    A = rng.uniform(-1, 1, (n, n)) + 3 * np.eye(n)
    stages = without_pivoting(A, rng.uniform(-1, 1, n))[1]
    fig, axes = plt.subplots(1, 4, figsize=(11, 3.4))
    for ax, k in zip(axes, (0, 1, 3, 7)):
        M = np.abs(stages[k][:, :n])
        ax.imshow(np.where(M == 0, np.nan, M), cmap=BLUES, vmin=0, vmax=3)
        if k < n - 1:
            ax.add_patch(plt.Rectangle((k - 0.5, k - 0.5), n - k, n - k, fill=False,
                                       ec=C.orange, lw=2.5, clip_on=False))
        ax.set_title(f"after {k} column{'s' * (k != 1)}" if k else "start")
        ax.set(xticks=[], yticks=[])
        ax.grid(False)
        for side in ax.spines.values():
            side.set_visible(True)
    fig.tight_layout()
    save(fig, __file__, "gaussian_elimination_shrinking_block.svg")


def tiny_pivot():
    pivots = np.logspace(-18, -1, 200)
    errors = {"no": [], "yes": []}
    for eps in pivots:
        A, b, exact = np.array([[eps, 1.0], [1.0, 1.0]]), np.array([1.0, 2.0]), 1 / (1 - eps)
        errors["no"].append(abs(without_pivoting(A, b)[0][0] / exact - 1))
        errors["yes"].append(abs(gaussian_elimination(A, b)[0] / exact - 1))
    p = pivots
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(p, np.finfo(float).eps / p, "--", color=C.gray, lw=1.5, label="machine epsilon / pivot")
    ax.loglog(p, np.maximum(errors["no"], 1e-17), ".", color=C.red, label="no row swap")
    ax.loglog(p, np.maximum(errors["yes"], 1e-17), ".", color=C.orange, label="partial pivoting")
    ax.set(xlabel=r"pivot $\delta$", ylabel="relative error in $x_1$", ylim=(3e-18, 1e3),
           title="A small pivot destroys the answer; a row swap saves it")
    ax.legend(loc="upper right")
    save(fig, __file__, "gaussian_elimination_tiny_pivot.svg")


if __name__ == "__main__":
    rotating_line()
    shrinking_block()
    tiny_pivot()
