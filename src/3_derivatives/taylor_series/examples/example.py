"""Compute sin(pi/4) from its Taylor series around 0, one more term at a time.

Run: python example.py
"""

import sys
from math import factorial
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from implementation.taylor_series import taylor_series


def sine_derivatives(k):
    """Derivatives of sin at 0 for the orders k: they repeat as 0, 1, 0, -1."""
    return np.array([0.0, 1.0, 0.0, -1.0])[k % 4]


def main():
    x = np.pi / 4
    print(f"sin(pi/4) = {np.sin(x):.10f}\n")
    print(f"{'terms':>5} {'polynomial':>13} {'error':>9} {'bound':>9}")
    for n in range(2, 11, 2):
        value = taylor_series(np.sin, 0.0, n, x, sine_derivatives)
        # No derivative of the sine exceeds 1, so the remainder is at most x^n / n!.
        print(f"{n:5d} {value:13.10f} {abs(value - np.sin(x)):9.1e} {x**n / factorial(n):9.1e}")


if __name__ == "__main__":
    main()
