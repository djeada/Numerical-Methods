"""Forward difference: the error follows the curvature of the function.

Taylor's theorem predicts the error h/2 * f''(x). Along a sine wave the estimate is
too low where the curve bends down and too high where it bends up.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.forward_difference import forward_difference
from numviz import C, use_style

def main():
    use_style()
    h = 0.2
    x = np.linspace(0, 2 * np.pi, 300)
    error = forward_difference(np.sin, x, h) - np.cos(x)
    predicted = -h / 2 * np.sin(x)  # f'' = -sin
    print(f"h = {h}: largest error {np.max(np.abs(error)):.4f}, predicted {np.max(np.abs(predicted)):.4f}")

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(7.2, 5.6), sharex=True)
    top.plot(x, np.sin(x), color=C.blue)
    top.text(np.pi / 2, 0.45, "bends down", ha="center", color=C.gray)
    top.text(3 * np.pi / 2, -0.5, "bends up", ha="center", color=C.gray)
    top.set(ylabel=r"$f(x)=\sin x$", title="Where the curve bends down, the estimate is too low")
    bottom.axhline(0, color=C.gray, lw=1)
    bottom.plot(x, error, color=C.orange, label="error of the forward difference, h = 0.2")
    bottom.plot(x, predicted, "--", color=C.ink, lw=1.5, label=r"prediction $\frac{h}{2}f''(x)$")
    bottom.set(xlabel="x", ylabel="error", ylim=(-0.12, 0.17))
    bottom.legend(loc="upper left")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
