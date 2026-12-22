"""Figures for local_optimization.md. Run: python plot_local_optimization.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from local_optimization.implementation.local_optimization import (
    bfgs,
    gradient_descent_optimize,
    newtons_method_optimize,
)
from matplotlib.colors import ListedColormap
from numviz import C, save, use_style

use_style()


def rosenbrock(p):
    return (1 - p[0]) ** 2 + 100 * (p[1] - p[0] ** 2) ** 2


def gradient(p):
    r = p[1] - p[0] ** 2
    return np.array([-2 * (1 - p[0]) - 400 * p[0] * r, 200 * r])


def hessian(p):
    return np.array([[2 + 1200 * p[0] ** 2 - 400 * p[1], -400 * p[0]], [-400 * p[0], 200]])


START = np.array([-1.2, 1.0])


def runs():
    """Iterates of the three repository solvers from the classical starting point."""
    out = {}
    for name, solve in (
        ("gradient descent", lambda g: gradient_descent_optimize(rosenbrock, g, START, 0.001, max_iterations=50000)),
        ("Newton", lambda g: newtons_method_optimize(rosenbrock, g, hessian, START)),
    ):
        path = []
        solve(lambda p: (path.append(p.copy()), gradient(p))[1])
        out[name] = np.array(path)
    path = [START]
    bfgs(rosenbrock, gradient, START, callback=lambda p: path.append(p.copy()))
    out["BFGS"] = np.array(path)
    return out


COLORS = {"gradient descent": C.orange, "Newton": C.violet, "BFGS": C.aqua}


def paths(data):
    X, Y = np.meshgrid(np.linspace(-1.8, 1.8, 400), np.linspace(-3.5, 2.4, 400))
    Z = rosenbrock((X, Y))
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.4), sharey=True)
    shown = {"gradient descent": 1000, "Newton": 99, "BFGS": 99}
    for ax, (name, path) in zip(axes, data.items()):
        ax.contour(X, Y, Z, levels=np.logspace(-1, 3.3, 12), colors=C.light, linewidths=1)
        p = path[: shown[name] + 1]
        ax.plot(*p.T, "o-", ms=4, lw=1.4, color=COLORS[name])
        ax.plot(1, 1, "*", color=C.ink, ms=14)
        ax.set(xlabel="x", xlim=(-1.8, 1.8), ylim=(-3.5, 2.4))
        n = len(path) - 1
        ax.set_title(f"{name}: {n:,} steps" if name != "gradient descent" else "gradient descent: first 1,000")
    axes[0].set_ylabel("y")
    fig.tight_layout()
    save(fig, __file__, "local_rosenbrock_paths.png")


def rates(data):
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for name, path in data.items():
        err = np.linalg.norm(path - 1, axis=1)
        k = np.arange(len(err)) + 1
        ax.loglog(k, np.maximum(err, 1e-16), "o-" if len(k) < 100 else "-", ms=4, color=COLORS[name], label=name)
    ax.set(xlabel="iteration number (starting at 1)", ylabel="distance to the minimizer",
           ylim=(1e-12, 10), title="Curvature turns 32,000 steps into 34, or 6")
    ax.legend(loc="lower right")
    save(fig, __file__, "local_convergence.svg")


def basins():
    """Which minimum of Himmelblau's function each start reaches."""
    minima = np.array([[3, 2], [-2.805118, 3.131313], [-3.779310, -3.283186], [3.584428, -1.848127]])
    n = 241
    X, Y = np.meshgrid(np.linspace(-5, 5, n), np.linspace(-5, 5, n))

    def g(x, y):
        a, b = x**2 + y - 11, x + y**2 - 7
        return 4 * x * a + 2 * b, 2 * a + 4 * y * b

    def label(x, y):
        d = (x[..., None] - minima[:, 0]) ** 2 + (y[..., None] - minima[:, 1]) ** 2
        return np.where(d.min(-1) < 1e-4, d.argmin(-1), 4)

    x, y = X.copy(), Y.copy()
    for _ in range(4000):
        gx, gy = g(x, y)
        x, y = x - 0.005 * gx, y - 0.005 * gy
    gd = label(x, y)
    x, y = X.copy(), Y.copy()
    for _ in range(200):
        gx, gy = g(x, y)
        hxx, hyy, hxy = 12 * x**2 + 4 * y - 42, 12 * y**2 + 4 * x - 26, 4 * (x + y)
        det = hxx * hyy - hxy**2
        x, y = x - (hyy * gx - hxy * gy) / det, y - (hxx * gy - hxy * gx) / det
    newton = label(x, y)
    print("GD lost", np.mean(gd == 4), "Newton not at a minimum", np.mean(newton == 4))
    cmap = ListedColormap(["#9dc8f7", "#f9c3a3", "#a5e6d6", "#c9bff5", "#8a8a8a"])
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5.2), sharey=True)
    for ax, lab, title in ((axes[0], gd, "Gradient descent: four tidy basins"),
                           (axes[1], newton, "Plain Newton: gray starts miss a minimum")):
        ax.imshow(lab, origin="lower", extent=(-5, 5, -5, 5), cmap=cmap, vmin=0, vmax=4, interpolation="nearest")
        ax.plot(*minima.T, "*", color=C.ink, ms=13)
        ax.set(xlabel="starting x", title=title)
        ax.grid(False)
    axes[0].set_ylabel("starting y")
    fig.tight_layout()
    save(fig, __file__, "local_basins.png")


if __name__ == "__main__":
    data = runs()
    paths(data)
    rates(data)
    basins()
