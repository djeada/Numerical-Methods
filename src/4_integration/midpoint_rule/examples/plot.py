"""The midpoint rule in two dimensions: a hill replaced by flat-topped blocks.

Each square cell gets the height of the hill at its centre, and the volume of
the blocks approximates the volume under the hill. Four blocks per side are
within 2.5 percent, and ten are within half a percent.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import erf

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.midpoint_rule import midpoint_rule_multidim
from numviz import BLUES, C, use_style


def hill(p):
    """Height at the points p, one row (x, y) per point."""
    return np.exp(-np.sum(p**2, axis=-1))


def main():
    use_style()
    bounds = [(-1, 2), (-1, 2)]
    exact = (np.sqrt(np.pi) / 2 * (erf(2) + erf(1))) ** 2

    s = np.linspace(-1, 2, 200)
    smooth = hill(np.stack(np.meshgrid(s, s), axis=-1))
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.2), layout="constrained", sharey=True)
    image = axes[0].pcolormesh(s, s, smooth, cmap=BLUES, vmin=0, vmax=1)
    axes[0].set(title=f"The hill: volume {exact:.4f}", ylabel="y")
    for ax, n in zip(axes[1:], (4, 10)):
        edges = np.linspace(-1, 2, n + 1)
        centres = (edges[1:] + edges[:-1]) / 2
        cx, cy = np.meshgrid(centres, centres)
        ax.pcolormesh(edges, edges, hill(np.stack([cx, cy], axis=-1)), cmap=BLUES, vmin=0, vmax=1)
        ax.plot(cx.ravel(), cy.ravel(), "o", ms=3.5, color=C.orange)
        volume = midpoint_rule_multidim(hill, bounds, n)
        ax.set_title(f"{n} x {n} blocks: {volume:.4f}")
        print(f"{n:2d} x {n:2d} blocks: volume {volume:.6f}, error {exact - volume:+.6f}")
    for ax in axes:
        ax.set(xlabel="x", aspect="equal", xticks=range(-1, 3), yticks=range(-1, 3))
        ax.grid(False)
    fig.colorbar(image, ax=axes, label="height")
    plt.show()


if __name__ == "__main__":
    main()
