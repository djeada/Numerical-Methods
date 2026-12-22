"""Euler's method is compound interest.

Money that grows continuously at 100% a year follows y' = y. A bank that pays
the interest once per period h computes exactly one Euler step per period, and
the balance approaches e = 2.718... as the payments become more frequent.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.euler import euler_method
from numviz import C, use_style


def main():
    use_style()
    t = np.linspace(0, 1, 200)
    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    ax.plot(t, np.exp(t), color=C.blue, label=f"continuous: {np.e:.3f}")
    for name, periods, alpha in (("monthly", 12, 1.0), ("quarterly", 4, 0.7), ("yearly", 1, 0.4)):
        time, balance = euler_method(lambda t, y: y, 0.0, [1.0], 1.0, 1 / periods)
        assert np.isclose(balance[-1], (1 + 1 / periods) ** periods)  # the bank's formula
        ax.plot(time, balance, "o-", ms=5, color=C.orange, alpha=alpha, label=f"{name}: {balance[-1]:.3f}")
        print(f"{name:>10}: {balance[-1]:.4f}, short of e by {np.e - balance[-1]:.4f}")
    ax.set(xlabel="time (years)", ylabel="balance", title="More frequent interest, closer to the exact growth")
    ax.legend(title="after one year", alignment="left")
    plt.show()


if __name__ == "__main__":
    main()
