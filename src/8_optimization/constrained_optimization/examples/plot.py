"""The best corner of a linear program changes when the prices change.

The same feasible region is optimized for three price vectors with the simplex
method. Run from any folder: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.constrained_optimization import linear_programming
from numviz import C, use_style

# x <= 4, y <= 3, x + 2y <= 8, together with x, y >= 0
A = np.array([[1.0, 0.0], [0.0, 1.0], [1.0, 2.0]])
B = np.array([4.0, 3.0, 8.0])
CORNERS = np.array([[0, 0], [4, 0], [4, 2], [2, 3], [0, 3]])


def main():
    use_style()
    s = np.array([-10.0, 10.0])
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), sharey=True)
    for ax, prices in zip(axes, ([3.0, -1.0], [2.0, 3.0], [1.0, 4.0])):
        prices = np.array(prices)
        best, value = linear_programming(-prices, A, B)  # the solver minimizes
        profit = -value
        print(f"prices {prices}: best corner {best}, profit {profit:g}")

        ax.fill(*CORNERS.T, color=C.blue, alpha=0.12, lw=0)
        ax.plot(*np.vstack([CORNERS, CORNERS[:1]]).T, color=C.blue)
        for level in profit * np.array([0.25, 0.5, 0.75, 1.0]):
            # points with prices[0] x + prices[1] y = level
            ax.plot(s, (level - prices[0] * s) / prices[1], ls="--", lw=1.8 if level == profit else 0.8,
                    color=C.orange if level == profit else C.gray)
        ax.annotate("", 0.9 * prices / np.linalg.norm(prices) + [1, 1], [1, 1],
                    arrowprops={"arrowstyle": "->", "color": C.gray, "lw": 1.8})
        ax.plot(*best, "o", color=C.orange, ms=10, mec="white")
        ax.set(xlabel="x", xlim=(-0.3, 5.2), ylim=(-0.3, 4.2), aspect="equal",
               title=f"profit = {prices[0]:g}x {prices[1]:+g}y, at most {profit:g}")
        ax.grid(False)
    axes[0].set_ylabel("y")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
