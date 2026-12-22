"""Relaxation: the factor omega sets the speed of the iteration x = cos x.

A step goes the fraction omega of the way from x to cos x. The error is
multiplied by about 1 - omega * 1.674 each time, the slopes seen in the plot.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.relaxation_method import relaxation_method
from numviz import C, use_style

SOLUTION = 0.7390851332151607


def errors(omega):
    """Error of every iterate of relaxation_method, started at 0."""
    iterates = []

    def g(x):
        iterates.append(x)
        return np.cos(x)

    relaxation_method(g, 0.0, omega=omega, tol=1e-12)
    return np.abs(np.array(iterates) - SOLUTION)


def main():
    use_style()
    fig, ax = plt.subplots()
    for omega, colour in ((0.3, C.violet), (1.0, C.orange), (0.6, C.aqua)):
        e = errors(omega)
        factor = abs(1 - omega * (1 + np.sin(SOLUTION)))
        ax.semilogy(e, "o-", ms=4, lw=1.4, color=colour, label=f"ω = {omega}: factor {factor:.3f}")
        print(f"omega = {omega}: {len(e)} iterations, predicted error factor {factor:.3f}")
    ax.set(xlabel="iteration", ylabel="error", ylim=(1e-13, 2), title="Going 60% of the way beats going all of it")
    ax.legend(loc="upper right")
    plt.show()


if __name__ == "__main__":
    main()
