"""Simpson's rule draws the Cornu spiral, until the grid is too coarse.

Every point of the spiral is a pair of integrals of cos and sin(pi t^2 / 2)
from 0 to s. The integrand oscillates faster and faster, so a fixed number of
subintervals works for small s and then fails suddenly.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import fresnel

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.simpson_rule import simpson_rule
from numviz import C, use_style


def spiral(s, n):
    """The point reached at arc length s, with n subintervals."""
    x = simpson_rule(lambda t: np.cos(np.pi * t**2 / 2), 0, s, n)
    y = simpson_rule(lambda t: np.sin(np.pi * t**2 / 2), 0, s, n)
    return x, y


def main():
    use_style()
    s = np.linspace(0, 5, 401)
    sin_part, cos_part = fresnel(s)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5), layout="constrained", sharey=True)
    for ax, n, color in zip(axes, (20, 60), (C.red, C.orange)):
        points = np.array([spiral(b, n) for b in s])
        miss = np.hypot(points[:, 0] - cos_part, points[:, 1] - sin_part)
        bad = np.flatnonzero(miss > 0.01)  # places with a visible error
        verdict = f"breaks down at s = {s[bad[0]]:.1f}" if bad.size else "good all the way"
        ax.plot(cos_part, sin_part, color=C.blue, lw=4, alpha=0.4, label="exact")
        ax.plot(points[:, 0], points[:, 1], color=color, lw=1.4, label="Simpson")
        ax.set(xlabel="x", aspect="equal", title=f"n = {n}: {verdict}")
        print(f"n = {n}: {verdict}, largest error {miss.max():.4f}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="lower right")
    plt.show()


if __name__ == "__main__":
    main()
