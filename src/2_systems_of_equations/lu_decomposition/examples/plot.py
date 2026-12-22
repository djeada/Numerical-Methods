"""One LU factorization serves every time step of a cooling rod.

The backward Euler method for the heat equation solves (I + r K) T_new = T_old in
each step, always with the same matrix. We factor it once and reuse the factors.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.lu_decomposition import lu_decomposition, solve_lu  # noqa: E402
from numviz import BLUES, use_style  # noqa: E402


def main():
    use_style()
    n, r = 99, 25.0  # interior points; r = time step / (grid spacing)^2
    K = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    P, L, U = lu_decomposition(np.eye(n) + r * K)

    x = np.linspace(0, 1, n + 2)
    T = np.where((x[1:-1] > 0.2) & (x[1:-1] < 0.5), 100.0, 0.0)
    shown = {0: T}
    for step in range(1, 101):
        T = solve_lu(P, L, U, T)
        if step in (1, 10, 40, 100):
            shown[step] = T
    print("1 factorization, 100 solves")

    fig, ax = plt.subplots()
    for (step, T), shade in zip(shown.items(), np.linspace(0.25, 1, len(shown))):
        ax.plot(x, np.r_[0, T, 0], color=BLUES(shade), label=f"step {step}")
    ax.set(xlabel="position along the rod", ylabel="temperature",
           title="A hot section cools: one matrix, 100 right-hand sides")
    ax.legend(loc="upper right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
