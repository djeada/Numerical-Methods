"""Gradient descent: the number of steps against the learning rate.

A valley with curvatures 1 and 10 is minimized with many learning rates. More is
better up to 2 / (1 + 10), then the count shoots up, and beyond 2 / 10 every run fails.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.gradient_descent import gradient_descent
from numviz import C, use_style

CURVATURE = np.array([1.0, 10.0])


def f(x):
    return CURVATURE @ x**2 / 2


def steps_needed(rate):
    """Count the steps of a run; NaN if gradient_descent reports a failure."""
    calls = 0

    def gradient(x):
        nonlocal calls
        calls += 1
        return CURVATURE * x

    try:
        gradient_descent(f, gradient, [10.0, 1.0], learning_rate=rate, max_iterations=5000)
    except ValueError:
        return np.nan
    return calls - 1


def main():
    use_style()
    rates = np.linspace(0.01, 0.22, 106)
    steps = np.array([steps_needed(rate) for rate in rates])
    best = np.nanargmin(steps)
    print(f"fewest steps: {steps[best]:.0f} at rate {rates[best]:.3f} (theory: {2 / 11:.3f})")
    print(f"largest rate that converged: {rates[~np.isnan(steps)].max():.3f} (limit: 0.2)")

    fig, ax = plt.subplots()
    ax.semilogy(rates, steps, "o", ms=4, color=C.orange, label="steps to a gradient below 1e-6")
    ax.axvline(2 / 11, ls="--", color=C.gray, label=r"best rate $2/(L+\mu)$")
    ax.axvspan(0.2, rates[-1], color=C.red, alpha=0.12, lw=0, label=r"beyond $2/L$: diverges")
    ax.set(xlabel="learning rate", ylabel="steps", ylim=(50, 3000), title="The best rate lies next to the cliff")
    ax.legend(loc="upper center")
    plt.show()


if __name__ == "__main__":
    main()
