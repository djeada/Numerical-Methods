"""Figures for constrained_optimization.md. Run: python plot_constrained_optimization.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from constrained_optimization.implementation.constrained_optimization import lagrange_multiplier_minimize
from matplotlib.colors import ListedColormap
from numviz import C, save, use_style

use_style()


def penalty_point(m):
    y = 3 * m / (4 + 3 * m)
    return np.array([2 * y, y])


def barrier_point(t):
    y = 0.5 + 0.5 * np.sqrt(1 + t / 3)
    return np.array([2 * y, y])


def paths():
    X, Y = np.meshgrid(np.linspace(-0.1, 4, 200), np.linspace(-0.1, 2.6, 200))
    fig, ax = plt.subplots(figsize=(8.2, 5.4))
    ax.fill([3, 0.4, 4, 4], [0, 2.6, 2.6, 0], color=C.blue, alpha=0.1, lw=0)
    ax.fill([3, 4, 4, 3.1], [0, 0, -0.1, -0.1], color=C.blue, alpha=0.1, lw=0)
    ax.contour(X, Y, X**2 + 2 * Y**2, levels=[0.5, 1.5, 3, 6, 10, 15, 21], colors=C.light, linewidths=1.2)
    ax.plot([0.4, 3.1], [2.6, -0.1], color=C.blue)
    ax.text(0.12, 2.15, "x + y = 3", color=C.blue)
    outer = np.array([penalty_point(m) for m in (0.1, 0.3, 1, 3, 10, 100)])
    inner = np.array([barrier_point(t) for t in (20, 12, 6, 3, 1, 0.1)])
    ax.plot(*outer.T, "o-", color=C.orange, mec="white", label=r"penalty, $\mu=0.1$ to $100$")
    ax.plot(*inner.T, "o-", color=C.aqua, mec="white", label=r"barrier, $t=20$ to $0.1$")
    ax.plot(2, 1, "*", color=C.ink, ms=16, label="constrained minimum")
    ax.text(3.0, 0.35, "feasible for\n$x+y\\geq3$", color=C.gray)
    ax.set(xlabel="x", ylabel="y", aspect="equal", xlim=(-0.1, 4), ylim=(-0.1, 2.6), title="Two ways to approach the same solution")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncols=3, fontsize=10)
    save(fig, __file__, "constrained_penalty_and_barrier.svg")


def accuracy():
    mu = np.logspace(0, 8, 30)
    best = np.array([2, 1])
    err = [np.linalg.norm(penalty_point(m) - best) for m in mu]
    cond = [np.linalg.cond(np.diag([2.0, 4.0]) + m) for m in mu]
    nu, aug = 0.0, []
    for _ in range(9):
        y = (30 - nu) / 34
        nu += 10 * (3 * y - 3)
        aug.append(np.linalg.norm([2 * y - 2, y - 1]))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    ax = axes[0]
    ax.loglog(mu, err, color=C.orange)
    ax.loglog(mu, cond, color=C.red)
    ax.text(3, 1e6, "condition number\nof the Hessian", color=C.red)
    ax.text(3, 1e-6, "error of the solution", color=C.orange)
    ax.set(xlabel=r"penalty weight $\mu$", title="Pure penalty: accuracy costs conditioning")
    ax = axes[1]
    ax.semilogy(np.arange(1, 10), aug, "o-", color=C.aqua)
    ax.set(xlabel="multiplier update", ylabel="error of the solution", title=r"Augmented Lagrangian, $\mu=10$ throughout")
    fig.tight_layout()
    save(fig, __file__, "constrained_penalty_accuracy.svg")


def newton_starts():
    f, gf = lambda p: p.sum(), lambda p: np.ones(2)
    h, gh = lambda p: np.array([p @ p - 2]), lambda p: 2 * p[None, :]
    hess = lambda p, lam: 2 * lam[0] * np.eye(2)
    s = np.linspace(-3, 3, 90)
    out = np.full((90, 90), 2)
    for i, y in enumerate(s):
        for j, x in enumerate(s):
            try:
                lagrange_multiplier_minimize(f, gf, h, gh, np.array([x, y]), max_iterations=100, hess_lagrangian=hess)
                out[i, j] = 0
            except ValueError as error:
                if "not a minimum" in str(error):
                    out[i, j] = 1
    print("to minimum, maximum, failed:", [round(np.mean(out == k), 3) for k in range(3)])
    path = []
    lagrange_multiplier_minimize(f, gf, h, gh, np.array([-1.5, -0.5]), hess_lagrangian=lambda p, lam: (path.append(p.copy()), hess(p, lam))[1])
    path = np.array(path)
    t = np.linspace(0, 2 * np.pi, 200)
    r = np.sqrt(2)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5))
    ax = axes[0]
    ax.plot(r * np.cos(t), r * np.sin(t), color=C.blue)
    ax.plot(*path.T, "o-", color=C.orange, mec="white")
    for i, off in zip(range(3), ((-20, 4), (-6, -16), (8, 4))):
        ax.annotate(f"$x_{i}$", path[i], xytext=off, textcoords="offset points", color=C.gray)
    ax.plot(-1, -1, "*", color=C.ink, ms=14, zorder=0)
    ax.set(xlim=(-1.75, -0.4), ylim=(-1.6, -0.25), aspect="equal", xlabel="x", ylabel="y", title="Newton closes in on the circle")
    ax = axes[1]
    ax.imshow(out, origin="lower", extent=(-3, 3, -3, 3), cmap=ListedColormap(["#a5e6d6", "#f4a9a9", "#8a8a8a"]), vmin=0, vmax=2, interpolation="nearest")
    ax.plot(r * np.cos(t), r * np.sin(t), color=C.blue)
    ax.plot(-1, -1, "*", color=C.ink, ms=14)
    ax.plot(1, 1, "X", color=C.ink, ms=10)
    ax.text(-1.5, -2.4, "to the minimum", ha="center")
    ax.text(1.5, 2.3, "to the maximum", ha="center")
    ax.grid(False)
    ax.set(xlabel="starting x", ylabel="starting y", title="Half the starts end at the maximum")
    fig.tight_layout()
    save(fig, __file__, "constrained_newton_kkt.png")


if __name__ == "__main__":
    paths()
    accuracy()
    newton_starts()
