"""The power method finds the direction in which a cloud of data is most spread out.

That direction, the first principal component, is the dominant eigenvector of the
covariance matrix, and the eigenvalue is the variance along it.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.power_method import power_method  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    rng = np.random.default_rng(1)
    height = rng.normal(0, 1, 300)
    data = np.column_stack([1.6 * height, 0.9 * height + 0.45 * rng.normal(size=300)])
    data -= data.mean(axis=0)
    covariance = data.T @ data / (len(data) - 1)

    variance, direction = power_method(covariance)
    print("covariance matrix:\n", covariance)
    print(f"largest variance {variance:.4f} in direction {direction}")
    print(f"variance measured along that direction: {np.var(data @ direction, ddof=1):.4f}")

    angles = np.linspace(0, 180, 181)
    units = np.array([np.cos(np.radians(angles)), np.sin(np.radians(angles))])
    best = np.degrees(np.arctan2(direction[1], direction[0])) % 180

    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    left.plot(*data.T, ".", ms=5, color=C.blue, alpha=0.5)
    left.axline((0, 0), direction, color=C.orange, label="dominant eigenvector")
    left.set(aspect="equal", xlabel="first measurement", ylabel="second measurement",
             title="The direction of largest spread", ylim=(-4.5, 4.5))
    left.legend(loc="upper left")
    right.plot(angles, np.var(data @ units, axis=0, ddof=1), color=C.blue, label="measured in every direction")
    right.plot(best, variance, "o", ms=9, color=C.orange, label="power method")
    right.set(xlabel="direction (degrees)", ylabel="variance of the data", ylim=(0, 5),
              title="The eigenvalue is the largest variance")
    right.legend(loc="upper right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
