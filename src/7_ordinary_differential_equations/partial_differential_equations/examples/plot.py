"""A pulse on a string, reflected again and again at the fixed ends.

The map shows the displacement over position and time. The pulse splits in two,
and each half turns upside down when it hits an end. Every time unit the halves
meet again: first inverted, then in the original shape.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.partial_differential_equations import wave_equation_explicit
from numviz import C, DIVERGING, use_style


def main():
    use_style()
    x = np.linspace(0, 1, 201)
    pulse = np.exp(-(((x - 0.3) / 0.05) ** 2))
    pulse[[0, -1]] = 0
    # Courant number 1: each step moves the wave by exactly one cell.
    t, _, u = wave_equation_explicit(pulse, np.zeros_like(x), x, 2.0, x[1] - x[0], 1.0)
    print(f"difference from the start after one period: {np.max(np.abs(u[-1] - pulse)):.1e}")

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 5), layout="constrained", width_ratios=[1.3, 1])
    image = left.pcolormesh(x, t, u, cmap=DIVERGING, vmin=-1, vmax=1, rasterized=True)
    left.set(xlabel="position x", ylabel="time t", title="Reflections flip the sign")
    left.grid(False)
    fig.colorbar(image, ax=left, label="displacement u")
    for time, color in ((0, C.blue), (0.2, C.orange), (0.5, C.aqua), (1, C.violet)):
        right.plot(x, u[np.argmin(np.abs(t - time))], color=color, label=f"t = {time:g}")
    right.set(xlabel="position x", ylabel="displacement u", title="Four moments")
    right.legend(loc="upper right")
    plt.show()


if __name__ == "__main__":
    main()
