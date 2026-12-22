"""Nearest points of a polygon, found by quadratic programming.

Minimizing |x - t|^2 over linear constraints projects the target t onto the
allowed region. Targets all around it show which constraints become active:
one on an edge, two at a corner. Run from any folder: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.convex_optimization import quadratic_programming
from numviz import C, use_style

# x >= 0, y >= 0, x + 2y <= 6, 2x + y <= 6
A = np.array([[-1.0, 0.0], [0.0, -1.0], [1.0, 2.0], [2.0, 1.0]])
B = np.array([0.0, 0.0, 6.0, 6.0])
CORNERS = np.array([[0, 0], [3, 0], [2, 2], [0, 3]])


def nearest(target):
    # |x - t|^2 = x^T x - 2 t^T x + constant, so Q = 2I and c = -2t
    return quadratic_programming(2 * np.eye(2), -2 * target, A_ub=A, b_ub=B)


def main():
    use_style()
    angles = np.linspace(0, 2 * np.pi, 48, endpoint=False)
    targets = np.array([1.3, 1.3]) + 3.4 * np.column_stack([np.cos(angles), np.sin(angles)])

    fig, ax = plt.subplots(figsize=(6.6, 6.4))
    ax.fill(*CORNERS.T, color=C.blue, alpha=0.12, lw=0)
    ax.plot(*np.vstack([CORNERS, CORNERS[:1]]).T, color=C.blue)
    styles = {1: ("one active constraint", C.orange), 2: ("two active: a corner", C.violet)}
    counts = {1: 0, 2: 0}
    for t in targets:
        x = nearest(t)
        active = int(np.sum(B - A @ x < 1e-6))
        label, color = styles[active]
        ax.plot(*np.array([t, x]).T, color=color, lw=1.2, label=None if counts[active] else label)
        ax.plot(*x, "o", color=color, ms=6)
        counts[active] += 1
    ax.plot(*targets.T, "o", color=C.gray, ms=4, label="target")
    ax.set(xlabel="x", ylabel="y", aspect="equal", xlim=(-2.5, 5.1), ylim=(-2.5, 5.9),
           title="The nearest allowed point is often a corner")
    ax.legend(loc="upper center", ncols=3, fontsize=9.5)
    print(f"{counts[1]} targets land on an edge, {counts[2]} on a corner")
    plt.show()


if __name__ == "__main__":
    main()
