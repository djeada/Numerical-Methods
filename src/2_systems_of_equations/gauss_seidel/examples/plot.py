"""Gauss-Seidel carries information in the direction of the sweep.

A rod is heated in the middle. In a Jacobi sweep, news travels one point to each
side. A Gauss-Seidel sweep from left to right carries it all the way to the right
end at once, but still only one point to the left.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.gauss_seidel import gauss_seidel  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    n = 41
    A = 2.1 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    b = np.zeros(n)
    b[n // 2] = 10.0
    exact = np.linalg.solve(A, b)
    points = np.arange(1, n + 1)

    fig, axes = plt.subplots(1, 3, figsize=(12, 3.8), sharey=True)
    x, done = np.zeros(n), 0
    for ax, sweeps in zip(axes, (1, 4, 16)):
        for _ in range(sweeps - done):
            x = gauss_seidel(A, b, x0=x, epsilon=np.inf)  # a single sweep
        done = sweeps
        ax.plot(points, exact, "--", color=C.blue, label="exact")
        ax.plot(points, x, "o-", ms=3, lw=1.5, color=C.orange, label="Gauss-Seidel")
        ax.set(xlabel="point (sweep runs left to right)",
               title=f"After {sweeps} sweep" + "s" * (sweeps > 1))
        print(f"after sweep {sweeps:2d}: {np.count_nonzero(x[: n // 2])} points reached on the left, "
              f"{np.count_nonzero(x[n // 2 + 1 :])} on the right")
    axes[0].set_ylabel("temperature")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
