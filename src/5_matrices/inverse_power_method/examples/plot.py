"""Inverse iteration as an eigenvalue detector: sweep the shift and record the find.

The matrix describes a chain of five masses and springs. Each shift leads to the
eigenvalue nearest to it, which gives a staircase with one step per eigenvalue.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.inverse_power_method import inverse_power_method  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    n = 5
    K = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    exact = 4 * np.sin(np.arange(1, n + 1) * np.pi / (2 * n + 2)) ** 2

    shifts = np.arange(-0.31, 4.3, 0.025)  # never exactly between two eigenvalues
    found = np.array([inverse_power_method(K, shift=s)[0] for s in shifts])
    print("exact eigenvalues:", exact.round(6))
    print("found            :", np.unique(found.round(6)))

    fig, ax = plt.subplots()
    for value in exact:
        ax.axhline(value, ls="--", lw=1.2, color=C.blue, label="exact eigenvalues" if value == exact[0] else None)
    ax.plot(shifts, shifts, color=C.gray, lw=1.2, label="eigenvalue = shift")
    ax.plot(shifts, found, ".", ms=5, color=C.orange, label="found by inverse iteration")
    ax.set(xlabel=r"shift $\sigma$", ylabel="eigenvalue", ylim=(-0.5, 5.8),
           title="Every shift finds its nearest eigenvalue")
    ax.legend(loc="upper left")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
