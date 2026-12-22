"""Differentiate cos x at pi/3 with central differences and watch the order.

Halving the step divides the error by four, until rounding takes over near h = 1e-5.

Run: python example.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from implementation.central_difference import (
    central_difference,
    central_difference_gradient,
)


def main():
    x, exact = np.pi / 3, -np.sin(np.pi / 3)
    print(f"derivative of cos x at pi/3, exact value {exact:.10f}\n")
    print(f"{'h':>7} {'estimate':>14} {'error':>10} {'h^2/6 * f_xxx':>14}")
    for h in (0.4, 0.2, 0.1, 0.05, 1e-5, 1e-10):
        estimate = central_difference(np.cos, x, h)
        print(f"{h:7.0e} {estimate:14.10f} {estimate - exact:10.1e} {h**2 / 6 * np.sin(x):14.1e}")

    def f(p):
        return p[0] ** 2 * p[1] + np.sin(p[1])

    print("\ngradient of x^2 y + sin y at (1.5, 0.5)")
    print("central difference:", central_difference_gradient(f, [1.5, 0.5]))
    print("exact             :", np.array([1.5, 1.5**2 + np.cos(0.5)]))


if __name__ == "__main__":
    main()
