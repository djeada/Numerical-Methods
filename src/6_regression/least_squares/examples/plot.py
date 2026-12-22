"""Fitting a circle with linear least squares.

A circle looks like a nonlinear problem, but its equation can be rewritten as
x^2 + y^2 = 2a x + 2b y + c with c = r^2 - a^2 - b^2. That is linear in a, b and
c, so one least-squares solve finds the centre and the radius, even when only
part of the circle was measured.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.least_squares import least_squares
from numviz import C, use_style


def main():
    use_style()
    rng = np.random.default_rng(2)
    angle = rng.uniform(-0.6, 2.6, 25)
    x = 4 + 3 * np.cos(angle) + rng.normal(0, 0.08, 25)
    y = 2 + 3 * np.sin(angle) + rng.normal(0, 0.08, 25)

    A = np.column_stack((2 * x, 2 * y, np.ones_like(x)))
    a, b, c = least_squares(A, x**2 + y**2)
    radius = np.sqrt(c + a**2 + b**2)
    print(f"centre ({a:.3f}, {b:.3f}), radius {radius:.3f}   (true: (4, 2) and 3)")

    t = np.linspace(0, 2 * np.pi, 300)
    fig, ax = plt.subplots(figsize=(6, 5.6), layout="constrained")
    ax.plot(4 + 3 * np.cos(t), 2 + 3 * np.sin(t), color=C.blue, lw=4, alpha=0.4, label="true circle")
    ax.plot(a + radius * np.cos(t), b + radius * np.sin(t), color=C.orange, label="fitted circle")
    ax.plot(x, y, "o", color=C.ink, ms=5, label="25 measurements")
    ax.plot(a, b, "+", color=C.orange, ms=14, mew=2.5)
    ax.set(xlabel="x", ylabel="y", aspect="equal", title="Half an arc is enough to find the circle")
    ax.legend(loc="center", bbox_to_anchor=(0.5, 0.33), fontsize=10)
    plt.show()


if __name__ == "__main__":
    main()
