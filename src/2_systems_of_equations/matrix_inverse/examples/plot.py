"""The inverse of a nearly singular matrix magnifies errors in b, in one direction.

We scatter b a little around its true value and multiply every sample by the
inverse. The round cloud of right-hand sides becomes a long, thin cloud of
solutions.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.inverse_matrix import inverse_matrix  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    A = np.array([[1.0, 1.0], [1.0, 1.1]])
    b = np.array([2.0, 2.1])  # the exact solution is (1, 1)
    A_inv = inverse_matrix(A)
    noise = 0.02 * np.random.default_rng(0).normal(size=(400, 2))
    right_sides = b + noise
    solutions = right_sides @ A_inv.T
    print("inverse:\n", A_inv)
    print(f"condition number: {np.linalg.cond(A):.0f}")
    print("spread of b:", noise.std(axis=0), " spread of x:", solutions.std(axis=0))

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8))
    panels = ((right_sides, b, C.blue, "b", "Right-hand sides, slightly uncertain"),
              (solutions, A_inv @ b, C.orange, "x", "Solutions, at the same scale"))
    for ax, (points, centre, color, name, title) in zip(axes, panels):
        ax.plot(*points.T, ".", ms=4, color=color)
        ax.plot(*centre, "*", ms=14, color=C.ink, label=f"exact {name}")
        ax.set(xlim=centre[0] + np.array([-1.3, 1.3]), ylim=centre[1] + np.array([-1.3, 1.3]),
               aspect="equal", xlabel=f"${name}_1$", ylabel=f"${name}_2$", title=title)
        ax.legend(loc="upper right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
