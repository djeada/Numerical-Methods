"""Taylor series: the centre decides where the polynomial is good.

The same four terms are spent on cos x around three different centres. Each cubic
hugs the curve near its own centre and leaves it further away.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.taylor_series import taylor_series
from numviz import C, use_style

def cosine_derivatives(center):
    """Derivatives of cos at the centre: cos, -sin, -cos, sin, and so on."""
    return lambda k: np.cos(center + k * np.pi / 2)


def main():
    use_style()
    x = np.linspace(-1.5, 6.5, 500)
    fig, ax = plt.subplots(figsize=(8, 4.4))
    ax.plot(x, np.cos(x), color=C.blue, lw=3, label="cos x")
    for center, colour in ((0.0, C.orange), (2.5, C.aqua), (5.0, C.violet)):
        p = taylor_series(np.cos, center, 4, x, cosine_derivatives(center))
        ax.plot(x, p, color=colour, label=f"4 terms around {center:g}")
        ax.plot(center, np.cos(center), "o", color=colour, mec="white", ms=9)
        good = x[np.abs(p - np.cos(x)) < 0.05]
        print(f"centre {center:g}: error below 0.05 from x = {good.min():.2f} to {good.max():.2f}")
    ax.set(xlabel="x", ylabel="f(x)", ylim=(-3, 2.6), title="Each polynomial knows only its own neighbourhood")
    ax.legend(loc="lower right")
    plt.show()


if __name__ == "__main__":
    main()
