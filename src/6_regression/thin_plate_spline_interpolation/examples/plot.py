"""How a metal sheet reacts when one support is raised.

All supports of a five by five grid are at height zero except one. The sheet
rises around it and, being stiff, dips below zero just beyond its neighbours.
This is the influence of a single data value on a thin-plate spline.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.thin_plate_spline_interpolation import thin_plate_spline_interpolation
from numviz import C, DIVERGING, use_style


def main():
    use_style()
    grid = np.arange(5.0)
    x, y = (v.ravel() for v in np.meshgrid(grid, grid))
    z = np.where((x == 2) & (y == 2), 1.0, 0.0)

    # The function solves the system again for every point, so keep the grid coarse.
    axis = np.linspace(0, 4, 33)
    sheet = np.array([[thin_plate_spline_interpolation(x, y, z, (u, v)) for u in axis] for v in axis])
    print(f"highest point {sheet.max():.3f}, lowest point {sheet.min():.3f}")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), layout="constrained")
    image = axes[0].contourf(axis, axis, sheet, levels=np.linspace(-1.05, 1.05, 22), cmap=DIVERGING)
    fig.colorbar(image, ax=axes[0], ticks=[-1, -0.5, 0, 0.5, 1], label="height")
    axes[0].plot(x, y, "o", color=C.ink, ms=4)
    axes[0].axhline(2, color=C.orange, lw=1.5, ls="--")
    axes[0].set(xlabel="x", ylabel="y", aspect="equal", title="Seen from above")
    axes[0].grid(False)
    axes[1].axhline(0, color=C.gray, lw=1.2)
    axes[1].plot(axis, sheet[16], color=C.orange)
    axes[1].plot(grid, z[y == 2], "o", color=C.ink)
    axes[1].set(xlabel="x", ylabel="height", title="Cut along the dashed line")
    plt.show()


if __name__ == "__main__":
    main()
