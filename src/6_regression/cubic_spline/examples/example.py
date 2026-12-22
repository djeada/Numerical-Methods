"""Two splines draw a curve that no function y(x) could.

A closed outline goes left and right, so y is not a function of x. Give every
point a parameter t instead, here the distance travelled from point to point,
and fit one spline to x(t) and another to y(t).

Run: python example.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.cubic_spline import cubic_spline
from numviz import C, use_style


def main():
    use_style()
    # Outline of a leaf, starting and ending at the stalk.
    x = np.array([0, 1.2, 2.6, 4.2, 5.8, 7.0, 5.6, 4.0, 2.4, 1.1, 0])
    y = np.array([0, 1.3, 2.0, 1.9, 1.1, 0.3, -0.5, -1.2, -1.5, -1.0, 0])
    t = np.concatenate(([0], np.cumsum(np.hypot(np.diff(x), np.diff(y)))))
    x_of_t, y_of_t = cubic_spline(t, x), cubic_spline(t, y)
    s = np.linspace(0, t[-1], 400)
    curve = np.array([(x_of_t(v), y_of_t(v)) for v in s])
    length = np.hypot(*np.diff(curve, axis=0).T).sum()
    print(f"length of the outline: polygon {t[-1]:.2f}, spline {length:.2f}")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), layout="constrained", width_ratios=[1, 1.4])
    for f, data, color, name in ((x_of_t, x, C.violet, "x(t)"), (y_of_t, y, C.aqua, "y(t)")):
        axes[0].plot(s, [f(v) for v in s], color=color, label=name)
        axes[0].plot(t, data, "o", color=color, ms=5)
    axes[0].set(xlabel="parameter t (distance travelled)", title="Two ordinary splines")
    axes[0].legend(loc="upper right")
    axes[1].plot(x, y, "o--", color=C.gray, lw=1.2, mfc=C.ink, mec=C.ink, label="11 points")
    axes[1].plot(*curve.T, color=C.orange, label="(x(t), y(t))")
    axes[1].set(xlabel="x", ylabel="y", aspect="equal", ylim=(-2.2, 3.4), title="Together they draw a leaf")
    axes[1].legend(loc="upper right", ncol=2)
    plt.show()


if __name__ == "__main__":
    main()
