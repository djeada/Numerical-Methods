"""The more the diagonal dominates, the fewer sweeps Jacobi needs.

The matrix has d on the diagonal and -1 on both sides of it, so each row's other
entries add up to at most 2. We count sweeps while d approaches 2 from above.

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.jacobi_method import jacobi_method  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    n = 30
    neighbours = np.eye(n, k=1) + np.eye(n, k=-1)
    exact = np.ones(n)


    def sweeps_needed(A, accuracy=1e-6):
        b, x, count = A @ exact, np.zeros(n), 0
        while np.abs(x - exact).max() > accuracy:
            x = jacobi_method(A, b, x0=x, epsilon=np.inf)  # a single sweep
            count += 1
        return count


    excess = np.logspace(-2, 1, 16)  # d - 2
    counts = [sweeps_needed((2 + e) * np.eye(n) - neighbours) for e in excess]
    for e, count in list(zip(excess, counts))[::5]:
        print(f"d = {2 + e:6.2f}: {count:4d} sweeps")

    fig, ax = plt.subplots()
    ax.loglog(excess, counts, "o", color=C.orange, label="sweeps to reach an error of $10^{-6}$")
    # Each sweep shrinks the largest error at least by the row ratio q = 2 / d.
    ax.loglog(excess, np.log(1e-6) / np.log(2 / (2 + excess)), "--", color=C.gray,
              label="bound from diagonal dominance")
    ax.set(xlabel="diagonal entry minus 2", ylabel="number of sweeps",
           title="Weak dominance means slow convergence")
    ax.legend(loc="upper right")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
