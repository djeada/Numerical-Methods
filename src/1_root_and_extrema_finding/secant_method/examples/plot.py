"""Secant method: the number of correct digits grows like the Fibonacci numbers.

The new error is about C times the product of the last two, so the digits of two
successive guesses add up to those of the next one, apart from a constant.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.secant_method import secant_method
from numviz import C, use_style

def f(x):
    """The root is the natural logarithm of 3."""
    return np.exp(x) - 3


def main():
    use_style()
    tried = []

    def recorded(x):
        tried.append(x)
        return f(x)

    secant_method(recorded, 1.0, 1.3, tol=1e-6)
    guesses = np.array(tried[:-1])  # the last evaluation only confirms the root
    error = np.abs(guesses - np.log(3))
    digits = -np.log10(error[error > 1e-14])
    n = np.arange(2, len(digits))
    constant = np.log10(2)  # -log10 of C = f'' / (2 f') = 1 / 2

    fig, ax = plt.subplots()
    ax.bar(n, digits[n - 2], color=C.aqua, width=0.6, label="digits two guesses ago")
    ax.bar(n, digits[n - 1], bottom=digits[n - 2], color=C.orange, width=0.6, label="digits of the last guess")
    ax.plot(n, digits[n] - constant, "D", color=C.ink, label="digits of this guess, minus 0.3")
    ax.set(xlabel="guess n", ylabel="correct decimal digits", xticks=n, title="Two guesses add up to the next")
    ax.legend(loc="upper left")
    for k, d in enumerate(digits):
        print(f"guess {k}: {guesses[k]:.12f}, {d:5.2f} digits")
    plt.show()


if __name__ == "__main__":
    main()
