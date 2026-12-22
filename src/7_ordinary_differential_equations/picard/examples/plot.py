"""The implicit midpoint rule keeps a rotation on its circle, but runs late.

Twelve steps of length 0.5 carry a point around the unit circle. picard_method
solves the midpoint equation in each step by substitution. Every computed point
lies on the circle, as it should; the error is entirely in the angle.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.picard import picard_method
from numviz import C, use_style


def rotation(t, y):
    return np.array([-y[1], y[0]])


def main():
    use_style()
    t, y = picard_method(rotation, 0.0, [1.0, 0.0], 6.0, 0.5, tol=1e-12)
    exact = np.column_stack([np.cos(t), np.sin(t)])
    lag = t - np.unwrap(np.arctan2(y[:, 1], y[:, 0]))
    print(f"largest distance from the circle: {np.max(np.abs(np.hypot(*y.T) - 1)):.1e}")
    print(f"lag after {len(t) - 1} steps: {lag[-1]:.4f} rad")

    s = np.linspace(0, 2 * np.pi, 300)
    fig, ax = plt.subplots(figsize=(6.4, 6), layout="constrained")
    ax.plot(np.cos(s), np.sin(s), color=C.light, lw=1.5, zorder=0)
    ax.plot(*exact.T, "o", ms=10, color=C.blue, alpha=0.45, label="exact")
    ax.plot(*y.T, "o", ms=6, color=C.orange, label="picard_method")
    for k in (0, 6, 12):
        ax.annotate(f"t = {t[k]:g}", 0.93 * exact[k], ha="right" if exact[k, 0] > 0 else "left", va="center", color=C.gray)
    ax.set(xlabel="x", ylabel="y", aspect="equal", title=f"On the circle, but {lag[-1]:.2f} rad late at t = 6")
    ax.legend(loc="center")
    plt.show()


if __name__ == "__main__":
    main()
