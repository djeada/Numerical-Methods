"""Measuring the area of a heart by throwing random points at it.

The heart is x^2 + (y - sqrt|x|)^2 <= 1. It is a unit disc whose vertical slices
were shifted up or down, which leaves its area at exactly pi. Monte Carlo needs
only a yes or no for each point, and it reports its own uncertainty.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.monte_carlo_integral import monte_carlo_integral_multidim
from numviz import C, use_style


BOX = ((-1.5, 1.5), (-1.5, 2.0))


def heart(p):
    """1 for the points (rows of p) inside the heart, 0 for the others."""
    x, y = p[:, 0], p[:, 1]
    return (x**2 + (y - np.sqrt(np.abs(x))) ** 2 <= 1).astype(float)


def main():
    use_style()
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.6), layout="constrained", sharey=True)
    for ax, n in zip(axes, (200, 5000)):
        area, error = monte_carlo_integral_multidim(heart, BOX, n, return_error=True)
        print(f"N = {n:5d}: area {area:.3f} +- {error:.3f}, exact {np.pi:.3f}")

        # The same seed gives the same points that the function used.
        (x0, x1), (y0, y1) = BOX
        p = np.array([x0, y0]) + np.array([x1 - x0, y1 - y0]) * np.random.default_rng(0).random((n, 2))
        inside = heart(p) == 1
        size = 5 if n < 1000 else 2
        ax.plot(*p[~inside].T, "o", ms=size, mew=0, color="#b0b0b0")
        ax.plot(*p[inside].T, "o", ms=size, mew=0, color=C.orange)
        x = np.linspace(-1, 1, 1001)
        for sign in (1, -1):
            ax.plot(x, np.sqrt(np.abs(x)) + sign * np.sqrt(1 - x**2), color=C.blue)
        ax.set(xlabel="x", aspect="equal", xlim=BOX[0], ylim=BOX[1])
        ax.set_title(f"{n} points: {area:.2f} ± {error:.2f}, exact {np.pi:.2f}")
        ax.grid(False)
    axes[0].set_ylabel("y")
    plt.show()


if __name__ == "__main__":
    main()
