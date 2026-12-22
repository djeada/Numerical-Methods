"""Heun's method against Euler's on a circular path.

The exact solution goes round the unit circle twice. Euler follows each tangent
and spirals outward. Heun averages the slopes at both ends of the step, bends
with the path, and is still close to the circle at the end.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.heun import heun_method

sys.path.insert(0, str(HERE.parents[2] / "euler" / "implementation"))
from euler import euler_method
from numviz import C, use_style


def rotation(t, y):
    return np.array([-y[1], y[0]])


def main():
    use_style()
    t_end, h = 4 * np.pi, np.pi / 15
    angle = np.linspace(0, 2 * np.pi, 300)
    fig, ax = plt.subplots(figsize=(6.4, 6), layout="constrained")
    ax.plot(np.cos(angle), np.sin(angle), color=C.blue, lw=4, alpha=0.5, label="exact circle")
    for name, method, color in (("Euler", euler_method, C.red), ("Heun", heun_method, C.orange)):
        _, y = method(rotation, 0.0, [1.0, 0.0], t_end, h)
        radius = np.hypot(*y[-1])
        ax.plot(y[:, 0], y[:, 1], "o-", ms=3.5, lw=1.4, color=color, label=f"{name}, ends at radius {radius:.2f}")
        print(f"{name}: radius {radius:.4f} after two turns ({len(y) - 1} steps)")
    ax.set(xlabel="x", ylabel="y", aspect="equal", ylim=(-3.4, 4.6), title="Two turns with 30 steps each")
    ax.legend(loc="upper left")
    plt.show()


if __name__ == "__main__":
    main()
