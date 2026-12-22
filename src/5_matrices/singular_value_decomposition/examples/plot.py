"""Smooth tables compress well: how fast the singular values fall for three matrices.

Each matrix tabulates something on a 100 x 100 grid: a smooth function of x and y,
a function with a jump along a curve, and pure noise. The error of the best rank-k
approximation is the next singular value.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.singular_value_decomposition import singular_value_decomposition_reduced  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    x = np.linspace(0, 1, 100)
    X, Y = np.meshgrid(x, x)
    tables = (("smooth, 1 / (1 + x + y)", 1 / (1 + X + Y), C.blue),
              ("jump along a circle", (X**2 + Y**2 < 0.6).astype(float), C.orange),
              ("random noise", np.random.default_rng(0).normal(size=X.shape), C.red))

    fig, ax = plt.subplots()
    for name, table, color in tables:
        U, S, Vt = singular_value_decomposition_reduced(table)
        s = np.diag(S)
        needed = np.argmax(s < 0.01 * s[0]) if np.any(s < 0.01 * s[0]) else len(s)
        print(f"{name:>24}: rank {needed:3d} gives an error below 1% (numerical rank {np.count_nonzero(s)})")
        kept = s[s > 0]
        ax.semilogy(np.arange(1, len(kept) + 1), kept / s[0], "o-", ms=3, lw=1.3, color=color, label=name)
    ax.set(xlabel="index", ylabel="singular value / largest one", ylim=(1e-14, 30),
           title="Smoothness decides how compressible a matrix is")
    ax.legend(loc="lower right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
