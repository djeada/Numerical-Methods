"""Figures for lu_decomposition.md. Run: python plot_lu_decomposition.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import C, DIVERGING, save, use_style

lu_decomposition = import_module(
    "2_systems_of_equations.lu_decomposition.implementation.lu_decomposition"
).lu_decomposition

use_style()


def bare(ax):
    ax.set(xticks=[], yticks=[])
    ax.grid(False)
    for side in ax.spines.values():
        side.set_visible(True)


def factors():
    A = np.array([[2.0, 3, -4], [3, -3, 2], [-2, 6, -1]])
    P, L, U = lu_decomposition(A)
    fig, axes = plt.subplots(1, 4, figsize=(11, 3.2))
    names = ("A", "PA: rows swapped", "L: multipliers", "U: after elimination")
    for ax, M, name in zip(axes, (A, P @ A, L, U), names):
        ax.imshow(M, cmap=DIVERGING, vmin=-9, vmax=9)
        for (i, j), v in np.ndenumerate(M):
            hidden = (name[0] == "L" and j > i) or (name[0] == "U" and j < i)
            if not hidden:
                ax.text(j, i, f"{v:.3g}", ha="center", va="center", fontsize=13, color=C.ink)
        ax.set_title(name, fontsize=11.5)
        bare(ax)
    for x, sign in ((0.505, "="), (0.752, r"$\times$")):
        fig.text(x, 0.46, sign, fontsize=18, ha="center", va="center", color=C.gray)
    fig.subplots_adjust(wspace=0.25, left=0.02, right=0.98)
    save(fig, __file__, "lu_decomposition_factors.svg")


def reuse_cost():
    n = 1000
    factor = n * (n - 1) * (4 * n + 1) / 6
    solve = 2 * n**2 - n
    k = np.unique(np.round(np.logspace(0, 4, 60)))
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(k, k * (factor + solve), color=C.gray, label="eliminate again every time")
    ax.loglog(k, 2 * n**3 + k * solve, color=C.aqua, label="form the inverse, then multiply")
    ax.loglog(k, factor + k * solve, color=C.orange, label="factor once, reuse L and U")
    ax.axvline(factor / solve, ls="--", lw=1.5, color=C.light, zorder=0)
    ax.text(factor / solve * 1.15, 4e12, "k = n/3", color=C.gray)
    ax.set(xlabel="number of right-hand sides k", ylabel="arithmetic operations",
           title="For n = 1000, hundreds of extra solves are nearly free")
    ax.legend(loc="upper left")
    save(fig, __file__, "lu_decomposition_reuse_cost.svg")


def fill_in():
    n = 16
    arrow = n * np.eye(n)
    arrow[0, 1:] = arrow[1:, 0] = 1
    fig, axes = plt.subplots(1, 4, figsize=(11, 3.4))
    orders = (("first", arrow), ("last", arrow[::-1, ::-1]))
    for pair, (where, A) in zip((axes[:2], axes[2:]), orders):
        _, L, U = lu_decomposition(A)
        both = np.tril(L, -1) + np.triu(U)
        for ax, M, name in zip(pair, (A, both), ("A", "L and U")):
            colour = np.where(M == 0, np.nan, np.where(A == 0, 1.0, 0.0))
            ax.imshow(colour, cmap=plt.matplotlib.colors.ListedColormap([C.blue, C.orange]),
                      vmin=0, vmax=1)
            ax.set_title(f"{name}: {np.count_nonzero(M)} nonzeros", fontsize=11.5)
            ax.set_xlabel(f"dense row and column {where}")
            bare(ax)
    fig.tight_layout()
    save(fig, __file__, "lu_decomposition_fill_in.svg")


if __name__ == "__main__":
    factors()
    reuse_cost()
    fill_in()
