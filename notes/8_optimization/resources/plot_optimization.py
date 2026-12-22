"""Figures for optimization.md. Run: python plot_optimization.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from local_optimization.implementation.local_optimization import bfgs, gradient_descent_optimize, newtons_method_optimize
from numviz import C, save, use_style

use_style()

START = np.array([1.5, -1.0])


def f(p):
    return (p[0] ** 2 - 1) ** 2 + 0.3 * p[0] + 2 * (p[1] - p[0] / 2) ** 2


def grad(p):
    r = p[1] - p[0] / 2
    return np.array([4 * p[0] * (p[0] ** 2 - 1) + 0.3 - 2 * r, 4 * r])


def hess(p):
    return np.array([[12 * p[0] ** 2 - 3, -2.0], [-2.0, 4.0]])


def recorded(solve):
    path = []
    solve(lambda p: (path.append(p.copy()), grad(p))[1])
    return np.array(path)


def contours(ax):
    X, Y = np.meshgrid(np.linspace(-1.9, 1.9, 300), np.linspace(-1.5, 1.4, 300))
    ax.contour(X, Y, f((X, Y)), levels=[-0.25, -0.1, 0.1, 0.32, 0.5, 0.75, 1.1, 1.6, 2.4, 3.6, 5.5], colors="#c4c4c4", linewidths=1, linestyles="solid")
    ax.set(xlabel="x", ylabel="y", aspect="equal")


def common_problem():
    gd = recorded(lambda g: gradient_descent_optimize(f, g, START, 0.05))
    newton = recorded(lambda g: newtons_method_optimize(f, g, hess, START))
    b = [START]
    bfgs(f, grad, START, callback=lambda p: b.append(p.copy()))
    b = np.array(b)
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8), sharey=True)
    ax = axes[0]
    contours(ax)
    for path, color, name in ((gd, C.orange, "gradient descent"), (newton, C.violet, "Newton"), (b, C.aqua, "BFGS")):
        ax.plot(*path.T, "o-", color=color, ms=4.5, lw=1.5, label=name)
    ax.plot(*START, "o", color=C.ink, ms=8)
    ax.annotate("start", START, xytext=(-6, -17), textcoords="offset points")
    ax.plot([-1.0356, 0.9601], [-0.5178, 0.4801], "*", color=C.ink, ms=14, zorder=5)
    ax.annotate("global, $f=-0.305$", (-1.0356, -0.5178), xytext=(-40, -62), textcoords="offset points")
    ax.annotate("local, $f=0.294$", (0.9601, 0.4801), xytext=(-48, 30), textcoords="offset points")
    ax.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="none", fontsize=10)
    ax.set_title("Same start, two different answers")
    ax = axes[1]
    contours(ax)
    ax.axvspan(-1.9, -0.9, color=C.red, alpha=0.12, lw=0)
    ax.axvline(-0.9, color=C.red, lw=1.5)
    p = np.array([-0.9, -0.45])
    ax.annotate("", p + np.array([-0.55, 0]), xytext=p, arrowprops=dict(arrowstyle="->", color=C.orange, lw=2.2))
    ax.text(-1.45, -0.36, r"$-\nabla f$", color=C.orange, ha="center")
    ax.plot(*p, "*", color=C.ink, ms=15)
    ax.annotate("constrained minimum,\n$f=-0.234$", p, xytext=(10, -36), textcoords="offset points")
    ax.text(-1.4, 1.1, "not allowed", color=C.red, ha="center")
    ax.set_title("With x at least -0.9, the slope is not zero")
    fig.tight_layout()
    save(fig, __file__, "optimization_common_problem.svg")


def stationary():
    x = np.linspace(-1.1, 1.1, 200)
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3), sharey=True)
    for ax, y, name, word in zip(axes, (x**4, -(x**4), x**3), ("$x^4$", "$-x^4$", "$x^3$"), ("minimum", "maximum", "neither")):
        ax.plot(x, y, color=C.blue)
        ax.plot(0, 0, "o", color=C.orange, ms=9)
        ax.set(title=f"{name}: {word}", xlabel="x", ylim=(-1.2, 1.2))
    fig.tight_layout()
    save(fig, __file__, "optimization_flat_points.svg")


if __name__ == "__main__":
    common_problem()
    stationary()
