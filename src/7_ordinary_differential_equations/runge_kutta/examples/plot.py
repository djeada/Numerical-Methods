"""RK4 on the Lorenz equations: how far ahead can we compute?

Two RK4 runs differ only in the step size, and both are accurate at first. The
equations multiply any small difference by a constant factor per unit of time,
so the runs part company, and a smaller step only postpones that moment.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.runge_kutta import runge_kutta_4
from numviz import C, use_style


def lorenz(t, u):
    x, y, z = u
    return np.array([10 * (y - x), x * (28 - z) - y, x * y - 8 / 3 * z])


def main():
    use_style()
    start, t_end = [1.0, 1.0, 1.0], 40.0
    t, coarse = runge_kutta_4(lorenz, 0.0, start, t_end, 0.01)
    fine = runge_kutta_4(lorenz, 0.0, start, t_end, 0.005)[1][::2]  # the same times
    distance = np.linalg.norm(coarse - fine, axis=1)
    parted = t[np.argmax(distance > 1)]
    print(f"difference at t = 5: {distance[t.searchsorted(5)]:.1e}")
    print(f"difference exceeds 1 at t = {parted:.1f}")

    fig, (top, bottom) = plt.subplots(2, 1, figsize=(9.5, 6), layout="constrained", sharex=True)
    top.plot(t, fine[:, 0], color=C.aqua, label="h = 0.005")
    top.plot(t, coarse[:, 0], color=C.orange, lw=1.3, label="h = 0.01")
    top.set(ylabel="x(t)", ylim=(-21, 29), title=f"Two step sizes agree until about t = {parted:.0f}")
    top.legend(loc="upper left", ncols=2)
    bottom.semilogy(t[1:], distance[1:], color=C.red, lw=1.5)
    bottom.set(xlabel="time t", ylabel="distance between runs", title="The difference grows exponentially, then saturates")
    for ax in (top, bottom):
        ax.axvline(parted, color=C.gray, ls="--", lw=1.2)
    plt.show()


if __name__ == "__main__":
    main()
