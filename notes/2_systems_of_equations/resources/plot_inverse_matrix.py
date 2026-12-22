"""Figures for inverse_matrix.md. Run: python plot_inverse_matrix.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import BLUES, C, save, use_style

inverse_matrix = import_module(
    "2_systems_of_equations.matrix_inverse.implementation.inverse_matrix"
).inverse_matrix
lu = import_module("2_systems_of_equations.lu_decomposition.implementation.lu_decomposition")

use_style()
A = np.array([[4.0, 7.0], [2.0, 6.0]])


def arrow(ax, v, color, label, offset):
    ax.annotate("", v, (0, 0), arrowprops=dict(arrowstyle="-|>", color=color, lw=2.2, shrinkA=0, shrinkB=0))
    ax.annotate(label, v, xytext=offset, textcoords="offset points", color=color, fontsize=12)


def map_and_undo():
    square = np.array([[0, 1, 1, 0, 0], [0, 0, 1, 1, 0]], float)
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.0))
    panels = (
        (square, np.eye(2), "Unit square", ("$e_1$", "$e_2$"), (-0.4, 1.7)),
        (A @ square, A, "A stretches it: area 10", ("$Ae_1=(4,2)$", "$Ae_2=(7,6)$"), (-1.5, 13.5)),
        (inverse_matrix(A) @ square, inverse_matrix(A), "$A^{-1}$ on the square: area 0.1",
         ("(0.6, -0.2)", "(-0.7, 0.4)"), (-1.05, 1.05)),
    )
    offsets = (((-2, -16), (-20, 2)), ((-10, -18), (-86, 2)), ((-14, -18), (-8, 8)))
    for ax, (shape, M, title, names, lim), off in zip(axes, panels, offsets):
        ax.fill(*shape, color=C.gray, alpha=0.13, lw=0)
        ax.plot(*shape, color=C.gray, lw=1)
        arrow(ax, M[:, 0], C.blue, names[0], off[0])
        arrow(ax, M[:, 1], C.orange, names[1], off[1])
        ax.set(xlim=lim, ylim=lim, aspect="equal", title=title)
    fig.tight_layout()
    save(fig, __file__, "inverse_matrix_map_and_undo.svg")


def unstable_solve():
    rng, n = np.random.default_rng(0), 30
    kappas = 10.0 ** np.arange(0, 15)
    rows = []
    for kappa in kappas:
        trials = []
        for _ in range(20):
            Q1, Q2 = (np.linalg.qr(rng.normal(size=(n, n)))[0] for _ in range(2))
            M = Q1 * np.logspace(0, -np.log10(kappa), n) @ Q2
            x = rng.normal(size=n)
            b = M @ x
            answers = lu.solve_lu(*lu.lu_decomposition(M), b), inverse_matrix(M) @ b
            trials.append([np.linalg.norm(b - M @ y) / np.linalg.norm(b) for y in answers]
                          + [np.linalg.norm(x - y) / np.linalg.norm(x) for y in answers])
        rows.append(np.median(trials, axis=0))
    rows = np.array(rows).T
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    for ax, (a, b), title in zip(axes, (rows[:2], rows[2:]),
                                 ("Residual: only the LU solve stays small",
                                  "Error in x: both grow with conditioning")):
        ax.loglog(kappas, b, "o-", ms=5, color=C.aqua, label=r"$x=A^{-1}b$")
        ax.loglog(kappas, a, "o-", ms=5, color=C.orange, label="solve with LU")
        ax.set(xlabel=r"condition number $\kappa(A)$", title=title)
        ax.legend(loc="upper left")
    axes[0].set_ylabel("relative size")
    fig.tight_layout()
    save(fig, __file__, "inverse_matrix_residual_vs_solve.svg")
    return rows


def lost_sparsity():
    n = 30
    T = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 4.0))
    for ax, M, name in zip(axes, (T, inverse_matrix(T)), ("A", "$A^{-1}$")):
        im = ax.imshow(np.where(M == 0, np.nan, np.abs(M)), cmap=BLUES, vmin=0)
        ax.set(xticks=[], yticks=[], title=f"{name}: {np.count_nonzero(M)} nonzero entries")
        ax.grid(False)
        for side in ax.spines.values():
            side.set_visible(True)
        fig.colorbar(im, ax=ax, shrink=0.8, label="absolute value")
    fig.tight_layout()
    save(fig, __file__, "inverse_matrix_lost_sparsity.svg")


if __name__ == "__main__":
    map_and_undo()
    unstable_solve()
    lost_sparsity()
