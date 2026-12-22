"""Backward difference: a corner is noticed only after it has passed.

The slope of |x| jumps from -1 to +1 at zero. The backward difference looks from
x - h to x, so it needs a full step beyond the corner to forget the old slope.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parents[3] / "tools")]

from implementation.backward_difference import backward_difference
from numviz import C, use_style

def main():
    use_style()
    x = np.linspace(-1, 2, 601)
    fig, ax = plt.subplots()
    ax.plot(x, np.where(x < 0, -1.0, 1.0), color=C.blue, label="true slope of |x|")
    for h, colour in ((1.0, C.orange), (0.5, C.aqua), (0.1, C.violet)):
        slope = backward_difference(np.abs, x, h)
        ax.plot(x, slope, color=colour, label=f"backward difference, h = {h}")
        print(f"h = {h}: slope reported at the corner {backward_difference(np.abs, 0.0, h):+.0f}, "
              f"correct again from x = {x[(slope > 1 - 1e-9)][0]:.2f}")
    ax.set(xlabel="x", ylabel="slope", ylim=(-1.2, 1.3), title="The estimate catches up one step after the corner")
    ax.legend(loc="lower right")
    plt.show()


if __name__ == "__main__":
    main()
