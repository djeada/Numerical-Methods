"""Figures for quadratic_programming.md. Run: python plot_quadratic_programming.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from convex_optimization.implementation.convex_optimization import _project_feasible
from numviz import C, save, use_style

use_style()

Q, c = np.diag([2.0, 8.0]), np.array([-8.0, -16.0])
A, b = np.array([[1.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]), np.array([3.0, 0.0, 0.0])
BEST = np.array([1.6, 1.4])


def iterates(n):
    x, out = np.zeros(2), []
    for _ in range(n):
        trial = x - (Q @ x + c) / 8
        out.append((x, trial))
        x = _project_feasible(trial, A, b, None, None, 1e-13)
    return out


def paths():
    X, Y = np.meshgrid(np.linspace(-0.4, 4.6, 200), np.linspace(-0.4, 3.4, 200))
    Z = (X - 4) ** 2 + 4 * (Y - 2) ** 2
    steps = iterates(6)
    pg = np.array([s[0] for s in steps])
    active = np.array([[0, 0], [0, 2], [1, 2], [1.6, 1.4]])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.7), sharey=True)
    for ax in axes:
        ax.contour(X, Y, Z, levels=np.linspace(0.5, 5, 10) ** 2, colors=C.light, linewidths=1)
        ax.fill([0, 3, 0], [0, 0, 3], color=C.blue, alpha=0.13, lw=0)
        ax.plot([0, 3, 0, 0], [0, 0, 3, 0], color=C.blue, lw=1.5)
        ax.plot(4, 2, "+", color=C.gray, ms=11, mew=2)
        ax.text(4, 2.13, "unconstrained\nminimum", ha="center", color=C.gray, fontsize=9)
        ax.plot(*BEST, "*", color=C.ink, ms=15, zorder=5)
        ax.set(xlabel="$x_1$", aspect="equal", xlim=(-0.4, 4.6), ylim=(-0.4, 3.4))
    ax = axes[0]
    for x, trial in steps[1:4]:
        ax.plot(*np.array([x, trial]).T, ":", color=C.gray, lw=1.6)
        ax.plot(*trial, "o", mfc="white", mec=C.gray, ms=6)
    for (x, trial), nxt in zip(steps[1:4], pg[2:]):
        ax.plot(*np.array([trial, nxt]).T, "-", color=C.gray, lw=0.9)
    ax.plot(*pg.T, "o-", color=C.orange, mec="white", lw=1.6)
    ax.set(ylabel="$x_2$", title="Projected gradient: step out, project back")
    ax = axes[1]
    ax.plot(*active.T, "o-", color=C.aqua, mec="white", lw=2.2)
    for p, text, off in zip(active, ("start", "drop $x_2\\geq0$", "hit the wall", ""), ((6, 7), (8, -14), (8, 5), (0, 0))):
        ax.annotate(text, p, xytext=off, textcoords="offset points", color=C.ink, fontsize=10)
    ax.set_title("Active set: three exact moves")
    fig.tight_layout()
    save(fig, __file__, "qp_two_methods.svg")


def dykstra():
    rows, rhs = np.array([[1.0, 1.0], [0.0, 1.0]]), np.array([1.0, 0.0])
    y = np.array([0.0, 3.0])

    def run(correct, sweeps):
        x, inc, pts = y, np.zeros((2, 2)), [y]
        for _ in range(sweeps):
            for i in range(2):
                z = x + inc[i] * correct
                x = z - max(rows[i] @ z - rhs[i], 0) / (rows[i] @ rows[i]) * rows[i]
                inc[i] = z - x
                pts.append(x)
        return np.array(pts)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6), sharey=True)
    for ax, pts, color, title in (
        (axes[0], run(0, 3), C.red, "Plain projections stop at the wrong point"),
        (axes[1], run(1, 12), C.aqua, "Dykstra's corrections find the nearest point"),
    ):
        ax.fill([-2.2, 1, 3.2, -2.2], [0, 0, -2.2, -2.2], color=C.blue, alpha=0.15, lw=0)
        ax.plot([-2.2, 3.2], [3.2, -2.2], color=C.blue, lw=1.3)
        ax.plot([-2.2, 3.2], [0, 0], color=C.blue, lw=1.3)
        ax.plot(*pts.T, "o-", color=color, mec="white", lw=1.5)
        ax.plot(*y, "o", color=C.ink)
        ax.text(0.12, 3, "y", va="center")
        ax.plot(0, 0, "*", color=C.ink, ms=15, zorder=5)
        ax.set(title=title, xlabel="$x_1$", aspect="equal", xlim=(-2.2, 2.4), ylim=(-1, 3.3))
    axes[0].set_ylabel("$x_2$")
    fig.tight_layout()
    save(fig, __file__, "qp_dykstra.svg")


def convergence():
    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    err = [np.linalg.norm(x - BEST) for x, _ in iterates(16)]
    k = np.arange(16)
    ax.semilogy(k, err, "o-", color=C.orange, label="projected gradient")
    ax.semilogy(k[1:], err[1] * 0.375 ** (k[1:] - 1), "--", color=C.gray, label=r"predicted factor $1-5/8$")
    ax.set(xlabel="iteration", ylabel="distance to the solution", title="The error shrinks by 0.375 per step on the active edge")
    ax.legend()
    save(fig, __file__, "qp_convergence.svg")


if __name__ == "__main__":
    paths()
    dykstra()
    convergence()
