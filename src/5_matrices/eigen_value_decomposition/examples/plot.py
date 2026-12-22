"""A matrix can be applied "half a time": fractional powers from A = P D P^-1.

Replacing D by D^t gives A^t for every real t, not only for whole steps. The
curves connect the points x, Ax, A^2 x, ... smoothly.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.eigen_value_decomposition import eigen_decomposition_full  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    A = np.array([[1.1, 0.3], [0.2, 0.7]])
    P, D, P_inv = eigen_decomposition_full(A)
    eigenvalues = np.diag(D)  # both positive, so real powers exist


    def power(t):
        return P @ np.diag(eigenvalues**t) @ P_inv


    half = power(0.5)
    print("eigenvalues:", eigenvalues)
    print("A^(1/2) =\n", half)
    print(f"largest error in A^(1/2) A^(1/2) - A: {np.abs(half @ half - A).max():.0e}")

    fig, ax = plt.subplots(figsize=(6.6, 6))
    for v in P.T:
        ax.axline((0, 0), v, ls="--", lw=1.3, color=C.gray)
    for i, angle in enumerate(np.radians([75, 105, 135, 165, 255, 285, 315, 345])):
        start = 2 * np.array([np.cos(angle), np.sin(angle)])
        path = np.array([power(t) @ start for t in np.linspace(0, 6, 121)])
        ax.plot(*path.T, lw=1.5, color=C.blue, label="$A^t x$, every $t$" if i == 0 else None)
        ax.plot(*path[::20].T, "o", ms=5, color=C.orange, label="$A^k x$, whole steps" if i == 0 else None)
    ax.set(xlim=(-3, 3), ylim=(-2.7, 2.7), aspect="equal", xlabel="$x_1$", ylabel="$x_2$",
           title="Between the powers (dashed: eigenvectors)")
    ax.legend(loc="upper right", framealpha=1, frameon=True, edgecolor="white")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
