"""Newton's method for the square root of 2 from starts near and far.

Far from the root a step only halves the error. Once the guess is of the right
size, the error is squared in every step and the curve plunges.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.newton_raphson import newton_raphson
from numviz import C, use_style

def errors(start):
    """Error of every guess that newton_raphson evaluates for x^2 = 2."""
    guesses = []

    def f(x):
        guesses.append(x)
        return x**2 - 2

    newton_raphson(f, lambda x: 2 * x, start)
    return np.abs(np.array(guesses) - np.sqrt(2))


def main():
    use_style()
    fig, ax = plt.subplots()
    for start, colour in ((2, C.orange), (100, C.aqua), (10_000, C.violet)):
        e = errors(start)
        ax.semilogy(np.maximum(e, 1e-16), "o-", ms=5, color=colour, label=f"start {start}")
        print(f"start {start:6d}: {len(e)} steps, error of the last guess {e[-1]:.1e}")
    k = np.arange(14)
    ax.semilogy(k, 10_000 / 2.0**k, "--", color=C.gray, label="halving")
    ax.set(xlabel="step", ylabel="error", ylim=(1e-16, 1e5), xticks=range(0, 19, 2), title="First the error halves, then it is squared")
    ax.legend(loc="lower left")
    plt.show()


if __name__ == "__main__":
    main()
