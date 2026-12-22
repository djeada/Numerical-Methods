"""Gauss's central-difference formula is at its best in the middle of the table.

The formula evaluates the polynomial through all the equally spaced nodes. Its
error is about the same function everywhere, multiplied by the product of the
distances to the nodes, and that product is far smaller in the centre.
(For the Gaussian bell curves in the same folder see plot_gaussian_rbf.py.)

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.gaussian_interpolation import gaussian_interpolation
from numviz import C, use_style


def main():
    use_style()
    nodes = np.linspace(0, 10, 11)
    x = np.linspace(0, 10, 1001)
    p = np.array([gaussian_interpolation(nodes, np.sin(nodes), q) for q in x])
    error = np.abs(p - np.sin(x))
    middle, end = error[(x > 5) & (x < 6)].max(), error[(x < 1) | (x > 9)].max()
    print(f"largest error next to the centre: {middle:.1e}")
    print(f"largest error in the end gaps   : {end:.1e}")

    fig, axes = plt.subplots(2, 1, figsize=(7.4, 5.6), sharex=True, layout="constrained")
    axes[0].plot(x, np.sin(x), color=C.blue, lw=4, alpha=0.4, label="sin x")
    axes[0].plot(x, p, color=C.orange, label="Gauss's formula")
    axes[0].plot(nodes, np.sin(nodes), "o", color=C.ink, label="table")
    axes[0].set(ylabel="y", ylim=(-1.3, 1.9), title="Eleven entries of a sine table")
    axes[0].legend(loc="upper center", ncol=3)
    axes[1].semilogy(x, np.maximum(error, 1e-8), color=C.red)
    axes[1].set(xlabel="x", ylabel="absolute error", ylim=(1e-6, 1e-1))
    axes[1].set_title(f"The error is {end / middle:.0f} times larger at the ends")
    plt.show()


if __name__ == "__main__":
    main()
