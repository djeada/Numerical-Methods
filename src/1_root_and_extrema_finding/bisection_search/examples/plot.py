"""Bisection sees only signs: three very different functions, one identical search.

All three functions change sign at the same point, so every midpoint is the same.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.bisection_search import bisection_search
from numviz import C, use_style

ROOT = 0.7
FUNCTIONS = [
    ("straight line", lambda x: x - ROOT, C.blue),
    ("almost flat", lambda x: 5 * (x - ROOT) ** 5, C.aqua),
    ("almost a jump", lambda x: np.arctan(40 * (x - ROOT)) / 2, C.violet),
]


def midpoints(f):
    """Run the search on [0, 2] and return the points it tried after the two ends."""
    tried = []

    def recorded(x):
        tried.append(x)
        return f(x)

    bisection_search(recorded, 0, 2, tol=1e-3)
    return np.array(tried[2:])


def main():
    use_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.3))
    x = np.linspace(0, 2, 400)
    left.axhline(0, color=C.gray, lw=1)
    for size, (name, f, colour) in zip((13, 8, 3), FUNCTIONS):
        c = midpoints(f)
        left.plot(x, f(x), color=colour, label=name)
        right.plot(np.arange(1, len(c) + 1), c, "o", ms=size, color=colour, label=name)
        print(f"{name:14s}: {len(c)} midpoints, result {c[-1]:.5f}")
    right.axhline(ROOT, ls="--", color=C.gray, lw=1.3)
    left.set(xlabel="x", ylabel="f(x)", ylim=(-1, 1.6), title="Three functions with the same root")
    left.legend(loc="upper left")
    right.set(xlabel="k", ylabel="midpoint k", title="Their midpoints coincide")
    right.legend()
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
