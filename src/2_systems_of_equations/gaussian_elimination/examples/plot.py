"""Elimination satisfies the equations almost perfectly, even when x is wrong.

The Hilbert matrix, with entries 1 / (i + j - 1), becomes ill-conditioned very
quickly. We choose x = (1, ..., 1), compute b = A x, and solve for x again.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.gaussian_elimination import gaussian_elimination  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    sizes = np.arange(2, 12)
    errors, residuals, conditions = [], [], []
    for n in sizes:
        i = np.arange(1, n + 1)
        A = 1 / (i[:, None] + i - 1)
        b = A @ np.ones(n)
        x = gaussian_elimination(A, b)
        errors.append(np.abs(x - 1).max())
        residuals.append(np.abs(b - A @ x).max())
        conditions.append(np.linalg.cond(A))
    print(f"n = {n}: residual {residuals[-1]:.0e}, error {errors[-1]:.0e}")

    fig, ax = plt.subplots()
    eps = np.finfo(float).eps
    ax.semilogy(sizes, eps * np.array(conditions), "--", color=C.gray,
                label="machine epsilon × condition number")
    ax.semilogy(sizes, errors, "o-", color=C.red, label="largest error in x")
    # An exact zero cannot be drawn on a logarithmic axis.
    ax.semilogy(sizes, np.maximum(residuals, eps / 4), "o-", color=C.orange,
                label="largest residual, b - Ax")
    ax.set(xlabel="size of the Hilbert matrix", ylabel="error or residual",
           title="Equations satisfied, solution wrong")
    ax.legend(loc="upper left")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
