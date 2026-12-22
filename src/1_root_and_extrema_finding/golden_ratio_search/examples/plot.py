"""Golden ratio search: how quickly the trial points close in on the minimum.

Each evaluation shortens the interval by the factor 0.618, and the distance of
the trial points from the minimum falls at the same rate.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.golden_ratio_search import golden_ratio_search
from numviz import C, use_style

def f(x):
    """A valley with its minimum at x = 1."""
    return x - np.log(x)


def main():
    use_style()
    tried = []

    def recorded(x):
        tried.append(x)
        return f(x)

    a, b = 0.2, 4.0
    best = golden_ratio_search(recorded, a, b, tol=1e-5)
    print(f"minimum at {best:.6f} (exact: 1) after {len(tried)} evaluations")

    k = np.arange(1, len(tried) + 1)
    # The first comparison needs two points; every later one adds a single point.
    length = (b - a) * ((np.sqrt(5) - 1) / 2) ** np.maximum(k - 2, 0)
    fig, ax = plt.subplots()
    ax.semilogy(k, length, "--", color=C.gray, label="interval being searched")
    ax.semilogy(k, np.abs(np.array(tried) - 1), "o-", ms=5, lw=1.2, color=C.orange, label="trial point to minimum")
    ax.set(xlabel="evaluation", ylabel="length", title="Every evaluation shrinks the search by 0.618")
    ax.legend()
    plt.show()


if __name__ == "__main__":
    main()
