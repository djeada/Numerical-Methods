"""How the step size shapes the path of gradient descent.

The same elongated bowl is descended with a cautious, a good and an almost
too long step. Run from any folder: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.local_optimization import gradient_descent_optimize
from numviz import C, use_style

CURVATURE = np.array([1.0, 12.0])  # f = (x^2 + 12 y^2) / 2
START = np.array([9.0, 2.0])


def f(p):
    return 0.5 * np.sum(CURVATURE * p**2)


def descend(step):
    """All iterates; the solver evaluates the gradient once at each of them."""
    path = []

    def grad(p):
        path.append(p.copy())
        return CURVATURE * p

    gradient_descent_optimize(f, grad, START, learning_rate=step, tol=1e-3)
    return np.array(path)


def main():
    use_style()
    x, y = np.meshgrid(np.linspace(-3, 10, 200), np.linspace(-2.6, 2.6, 200))
    z = 0.5 * (CURVATURE[0] * x**2 + CURVATURE[1] * y**2)
    limit = 2 / CURVATURE.max()
    cases = (
        (0.1 * limit, "Short: safe but slow", C.aqua),
        (2 / CURVATURE.sum(), "Best fixed step", C.orange),
        (0.98 * limit, "Almost too long: zigzag", C.red),
    )
    fig, axes = plt.subplots(3, 1, figsize=(7.6, 8.6), sharex=True)
    for ax, (step, title, color) in zip(axes, cases):
        path = descend(step)
        print(f"step {step:.4f} ({step / limit:.2f} of the limit): {len(path) - 1} iterations")
        ax.contour(x, y, z, levels=[1, 4, 10, 20, 35, 55], colors=C.light, linewidths=1)
        ax.plot(*path.T, "o-", color=color, ms=4, lw=1.3)
        ax.plot(0, 0, "*", color=C.ink, ms=13)
        ax.set(ylabel="y", ylim=(-2.6, 2.6), title=f"{title} (step {step:.3f}, {len(path) - 1} iterations)")
        ax.grid(False)
    axes[-1].set_xlabel("x")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
