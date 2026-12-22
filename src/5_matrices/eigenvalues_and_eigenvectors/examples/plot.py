"""Where does a matrix push each point of the plane?

Every arrow points from x towards Ax. Only on the two eigenvector lines do the
arrows run along the line through the origin: outwards where the eigenvalue is
above one, inwards where it is between zero and one.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.eigenvalues_and_eigenvectors import find_eigenvalues, find_eigenvectors  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    A = np.array([[1.2, 0.6], [0.3, 0.9]])
    eigenvalues, eigenvectors = find_eigenvalues(A), find_eigenvectors(A)
    for value, v in zip(eigenvalues, eigenvectors.T):
        print(f"eigenvalue {value:.4f}, direction {v}, |Av - lambda v| = {np.linalg.norm(A @ v - value * v):.0e}")

    grid = np.linspace(-2, 2, 13)
    x = np.array(np.meshgrid(grid, grid))
    move = np.einsum("ij,jkl->ikl", A, x) - x

    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    ax.quiver(*x, *move, color=C.gray, angles="xy", scale_units="xy", scale=4, width=0.003)
    for value, v, color in zip(eigenvalues, eigenvectors.T, (C.orange, C.aqua)):
        ax.axline((0, 0), v, color=color, lw=1.5, label=rf"$\lambda$ = {value:.2f}")
        on_line = v * np.array([-2, -1.2, 1.2, 2])[:, None]
        ax.quiver(*on_line.T, *(on_line @ A.T - on_line).T, color=color, angles="xy",
                  scale_units="xy", scale=1.5, width=0.009, zorder=3)
    ax.set(xlim=(-2.4, 2.4), ylim=(-2.4, 2.9), aspect="equal", xlabel="$x_1$", ylabel="$x_2$",
           title="Eigenvectors: moved along their own line")
    ax.legend(loc="upper right", ncol=2)
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
