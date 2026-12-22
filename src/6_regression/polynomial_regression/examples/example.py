"""Residuals show what the fitted curve hides.

A braking distance grows with the square of the speed. A straight line through
the measurements looks acceptable, but its residuals form a clear arch. After a
fit of degree 2 only irregular scatter remains.

Run: python example.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.polynomial_regression import polynomial_regression
from numviz import C, use_style


def main():
    use_style()
    rng = np.random.default_rng(3)
    speed = np.arange(8.0, 37.0, 2.0)  # metres per second
    distance = 0.8 * speed + speed**2 / 14 + rng.normal(0, 1.5, speed.size)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3), layout="constrained")
    axes[0].plot(speed, distance, "o", color=C.ink, ms=5, label="measurements")
    axes[1].axhline(0, color=C.gray, lw=1.2)
    for degree, color in ((1, C.red), (2, C.orange)):
        # Coefficients come constant term first, as polyval in this module expects.
        fitted = np.polynomial.polynomial.polyval(speed, polynomial_regression(speed, distance, degree))
        residual = distance - fitted
        print(f"degree {degree}: root-mean-square residual {np.sqrt(np.mean(residual**2)):.2f} m")
        axes[0].plot(speed, fitted, color=color, label=f"degree {degree}")
        axes[1].plot(speed, residual, "o-", color=color, lw=1.2, ms=5, label=f"degree {degree}")
    axes[0].set(xlabel="speed (m/s)", ylabel="stopping distance (m)", title="Both fits look reasonable")
    axes[1].set(xlabel="speed (m/s)", ylabel="residual (m)", title="The residuals tell them apart")
    axes[0].legend()
    axes[1].legend(loc="upper center")
    plt.show()


if __name__ == "__main__":
    main()
