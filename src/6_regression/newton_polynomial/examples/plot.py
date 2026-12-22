"""Solving an equation by interpolating the other way round.

Where is cos x = x? Tabulate y = cos x - x, exchange the roles of x and y, and
evaluate the polynomial x(y) at y = 0. No iteration is needed, as long as y is
monotone. Newton's form suits the job: another point is just another term.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.newton_polynomial import newton_polynomial
from numviz import C, use_style


ROOT = 0.7390851332151607  # cos x = x, correct to all digits


def main():
    use_style()
    x = np.array([0.5, 1.0, 0.75, 0.6, 0.9])
    y = np.cos(x) - x
    print("points   estimate of the root    error")
    for n in range(2, 6):
        estimate = newton_polynomial(y[:n], x[:n], 0.0)
        print(f"{n:6d} {estimate:22.8f} {abs(estimate - ROOT):8.0e}")

    line, estimate = (newton_polynomial(y[:n], x[:n], 0.0) for n in (2, 5))
    levels = np.linspace(-0.6, 0.5, 200)
    inverse = [newton_polynomial(y, x, level) for level in levels]
    fig, ax = plt.subplots(layout="constrained")
    ax.plot(levels, inverse, color=C.orange, label="polynomial x(y) through 5 points")
    ax.plot(y[:2], x[:2], "--", color=C.aqua, label=f"2 points: root at {line:.4f}")
    ax.plot(y, x, "o", color=C.ink, label="table")
    ax.axvline(0, color=C.gray, lw=1.2)
    ax.plot(0, estimate, "o", color=C.red, ms=10, label=f"5 points: root at {estimate:.6f}")
    ax.set(xlabel="y = cos x - x", ylabel="x", title="Read the root where y is zero")
    ax.legend(loc="upper right")
    plt.show()


if __name__ == "__main__":
    main()
