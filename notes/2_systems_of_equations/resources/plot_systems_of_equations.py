"""Figures for systems_of_equations.md. Run: python plot_systems_of_equations.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import C, save, use_style

CHAPTER = "2_systems_of_equations"
gaussian = import_module(f"{CHAPTER}.gaussian_elimination.implementation.gaussian_elimination")
lu = import_module(f"{CHAPTER}.lu_decomposition.implementation.lu_decomposition")
inverse = import_module(f"{CHAPTER}.matrix_inverse.implementation.inverse_matrix")
jacobi_method = import_module(f"{CHAPTER}.jacobi_method.implementation.jacobi_method").jacobi_method
gauss_seidel = import_module(f"{CHAPTER}.gauss_seidel.implementation.gauss_seidel").gauss_seidel

use_style()


def rows_and_columns():
    A, b = np.array([[2.0, 1.0], [1.0, 3.0]]), np.array([5.0, 5.0])
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.7))
    t = np.array([-0.5, 5.5])
    left.plot(t, 5 - 2 * t, color=C.blue, label="$2x_1+x_2=5$")
    left.plot(t, (5 - t) / 3, color=C.orange, label="$x_1+3x_2=5$")
    left.plot(2, 1, "o", color=C.ink, zorder=5)
    left.annotate("(2, 1) satisfies both", (2, 1), xytext=(10, 8), textcoords="offset points", color=C.gray)
    left.set(xlim=(-0.5, 5.5), ylim=(-0.5, 5.5), xlabel="$x_1$", ylabel="$x_2$", title="By rows: where do the lines meet?")
    left.legend(loc="upper right")

    def arrow(start, v, color, text, spot):
        right.annotate("", start + v, start, arrowprops=dict(arrowstyle="-|>", lw=2.2, color=color, shrinkA=0, shrinkB=0))
        right.text(*spot, text, color=color, fontsize=12)

    a1, a2, origin = A[:, 0], A[:, 1], np.zeros(2)
    arrow(origin, b, C.gray, "$b=(5,5)$", (3.85, 5.1))
    arrow(origin, a1, C.blue, "$a_1=(2,1)$", (1.6, 0.45))
    arrow(a1, a1, C.blue, "$2a_1$", (3.3, 1.2))
    arrow(2 * a1, a2, C.orange, "$1a_2$", (4.65, 3.2))
    arrow(origin, a2, C.orange, "$a_2=(1,3)$", (0.35, 3.2))
    right.set(xlim=(-0.5, 5.8), ylim=(-0.5, 5.8), title="By columns: which mix reaches b?")
    for ax in (left, right):
        ax.set_aspect("equal")
    fig.tight_layout()
    save(fig, __file__, "systems_of_equations_rows_and_columns.svg")


def conditioning():
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.5), sharey=True)
    cases = ((np.array([[1.0, 1.0], [1.0, -1.0]]), np.array([2.0, 0.0]), 0.1, "Well conditioned: moves by 0.05"),
             (np.array([[1.0, 1.0], [1.0, 1.1]]), np.array([2.0, 2.1]), 0.1, "Nearly parallel: moves by 1"))
    t = np.array([-0.5, 3.0])
    for ax, (A, b, shift, title) in zip(axes, cases):
        ax.plot(t, (b[0] - A[0, 0] * t) / A[0, 1], color=C.blue, label="equation 1")
        for rhs, style in ((b, "-"), (b - [0, shift], "--")):
            x = gaussian.gaussian_elimination(A, rhs)
            ax.plot(t, (rhs[1] - A[1, 0] * t) / A[1, 1], style, color=C.orange,
                    label="equation 2" if style == "-" else "equation 2, right side less 0.1")
            ax.plot(*x, "o" if style == "-" else "s", color=C.ink if style == "-" else C.red, zorder=5)
        ax.set(xlim=(-0.5, 3), ylim=(-0.7, 3.3), xlabel="$x_1$", title=title)
    axes[0].set_ylabel("$x_2$")
    axes[1].legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "systems_of_equations_conditioning.svg")


def rod(n=50, loss=0.1, air=20.0, ends=100.0):
    """Steady temperatures of a heated rod that leaks heat to the air."""
    A = (2 + loss) * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = np.full(n, loss * air)
    b[[0, -1]] += ends
    r = np.arccosh(1 + loss / 2)  # exact solution of the difference equation
    i = np.arange(1, n + 1) - (n + 1) / 2
    exact = air + (ends - air) * np.cosh(r * i) / np.cosh(r * (n + 1) / 2)
    return A, b, exact


def comparison():
    A, b, exact = rod()
    n = len(b)
    sweep = 2 * n**2 - n
    factor = n * (n - 1) * (4 * n + 1) / 6
    grid = np.arange(n + 2)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.2, 4.7))
    left.plot(grid, np.r_[100, exact, 100], "--", color=C.blue, label="exact", zorder=5)
    for method, color, name in ((jacobi_method, C.aqua, "Jacobi"), (gauss_seidel, C.orange, "Gauss-Seidel")):
        x, errors = np.zeros(n), [np.abs(exact).max()]
        for k in range(1, 901):
            x = method(A, b, x0=x, epsilon=np.inf)  # infinite tolerance: one sweep
            errors.append(np.abs(x - exact).max())
            if k == 20:
                left.plot(grid, np.r_[100, x, 100], color=color, label=f"{name}, 20 sweeps")
        right.loglog(sweep * np.arange(1, 901), errors[1:], color=color, label=name)
    direct = (
        (factor + sweep, lu.solve_lu(*lu.lu_decomposition(A), b), "o", C.violet, "elimination or LU"),
        (2 * n**3 + sweep, inverse.solve_inverse_matrix(A, b), "s", C.red, "explicit inverse"),
    )
    for work, x, marker, color, name in direct:
        right.loglog(work, np.abs(x - exact).max(), marker, ms=9, color=color, label=name)
    left.set(xlabel="grid point", ylabel="temperature", title="After 20 sweeps the middle is still cold", ylim=(0, 105))
    left.legend(loc="upper center")
    right.set(xlabel="arithmetic operations", ylabel="largest error", title="At this size, direct methods win", ylim=(1e-15, 1e3))
    right.legend(loc=(0.03, 0.24))
    fig.tight_layout()
    save(fig, __file__, "systems_of_equations_comparison.svg")


if __name__ == "__main__":
    rows_and_columns()
    conditioning()
    comparison()
