"""Figures for newton_and_quasi_newton.md. Run: python plot_newton_and_quasi_newton.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from local_optimization.implementation.local_optimization import bfgs
from numviz import C, save, use_style

use_style()


def models():
    f = lambda x: x - np.log(x)
    x = np.linspace(0.12, 2.2, 400)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4), sharey=True)
    for i, (ax, x0) in enumerate(zip(axes, (0.5, 0.75))):
        g, b = 1 - 1 / x0, 1 / x0**2
        new = x0 - g / b
        m = f(x0) + g * (x - x0) + b / 2 * (x - x0) ** 2
        ax.plot(x, f(x), color=C.blue, label=r"$f(x)=x-\ln x$")
        near = np.abs(x - x0) < 0.45
        ax.plot(x[near], m[near], "--", color=C.orange, label="quadratic model")
        ax.plot(x0, f(x0), "o", color=C.ink, ms=8, label=f"$x_{i}={x0}$")
        ax.plot(new, f(x0) + g * (new - x0) + b / 2 * (new - x0) ** 2, "v", color=C.orange, ms=9,
                label=f"model minimum, $x_{i + 1}={new:.4g}$")
        ax.axvline(1, color=C.light, lw=1.5, zorder=0)
        ax.set(xlabel="x", ylim=(0.85, 2.7), title=f"Step {i + 1}: error {1 - x0:.4g} becomes {1 - new:.4g}")
        ax.legend(loc="upper right")
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "newton_quadratic_models.svg")


def saddle():
    f = lambda x, y: x**4 / 4 - x**2 / 2 + y**2 / 2
    X, Y = np.meshgrid(np.linspace(-1.6, 1.6, 200), np.linspace(-0.9, 0.9, 200))
    grad = lambda p: np.array([p[0] ** 3 - p[0], p[1]])
    path = [np.array([0.3, 0.5])]
    for _ in range(3):
        p = path[-1]
        path.append(p - grad(p) / np.array([3 * p[0] ** 2 - 1, 1.0]))
    path = np.array(path)
    down = []
    bfgs(lambda p: f(*p), grad, path[0], callback=lambda p: down.append(p.copy()))
    down = np.vstack([path[:1], down])
    fig, ax = plt.subplots(figsize=(8, 4.6))
    ax.contour(X, Y, f(X, Y), levels=np.linspace(-0.24, 0.6, 15), colors=C.light, linewidths=1)
    ax.plot(*path.T, "o-", color=C.red, mec="white", label="Newton, full steps")
    ax.plot(*down.T, "o-", color=C.aqua, mec="white", label="BFGS with line search")
    ax.plot([-1, 1], [0, 0], "*", color=C.ink, ms=14, label="minima")
    ax.plot(0, 0, "x", color=C.ink, ms=9, mew=2)
    ax.annotate("saddle", (0, 0), xytext=(-0.08, -0.17), ha="right", color=C.gray)
    ax.set(xlabel="x", ylabel="y", title="Newton is happy to land on a saddle point")
    ax.legend(loc="upper left", frameon=True, framealpha=0.95, edgecolor="none")
    save(fig, __file__, "newton_saddle.svg")


def learned_curvature():
    A = np.diag([1.0, 10.0])
    pts = [np.array([10.0, 1.0])]
    bfgs(lambda p: 0.5 * p @ A @ p, lambda p: A @ p, pts[0], callback=lambda p: pts.append(p.copy()))
    H, I, Hs = np.eye(2), np.eye(2), [np.eye(2)]
    for p, q in zip(pts, pts[1:]):
        s, y = q - p, A @ (q - p)
        rho = 1 / (y @ s)
        H = (I - rho * np.outer(s, y)) @ H @ (I - rho * np.outer(y, s)) + rho * np.outer(s, s)
        Hs.append(H)
    t = np.linspace(0, 2 * np.pi, 200)
    circle = np.array([np.cos(t), np.sin(t)])
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.5), sharex=True, sharey=True)
    for ax, k in zip(axes, (0, 1, 2, 3)):
        true = np.linalg.cholesky(np.linalg.inv(A)) @ circle
        ax.plot(*true, color=C.blue, label="true Hessian")
        ax.plot(*(np.linalg.cholesky(Hs[k]) @ circle), "--", color=C.orange, label="BFGS")
        ax.set(title=f"after {k} updates" if k != 1 else "after 1 update", xlabel="$p_1$", aspect="equal",
               xlim=(-1.55, 1.55), ylim=(-1.55, 1.55))
    axes[0].set_ylabel("$p_2$")
    axes[0].legend(loc="upper center", ncols=1, fontsize=9)
    fig.tight_layout()
    save(fig, __file__, "bfgs_learned_curvature.svg")
    for H in Hs:
        print(H.round(4).tolist())


if __name__ == "__main__":
    models()
    saddle()
    learned_curvature()
