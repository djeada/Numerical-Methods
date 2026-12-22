"""Figures for power_method.md. Run: python plot_power_method.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()
A = np.array([[2.0, 1.0], [1.0, 3.0]])


def iterate(M, x, steps):
    """Unit iterates of the power method, starting with x itself."""
    out = [x / np.linalg.norm(x)]
    for _ in range(steps):
        y = M @ out[-1]
        out.append(y / np.linalg.norm(y))
    return np.array(out)


def turning():
    lam, V = np.linalg.eigh(A)
    v1 = V[:, 1] * np.sign(V[0, 1])
    v2 = V[:, 0] * np.sign(V[0, 0])
    xs = iterate(A, np.array([1.0, 0.0]), 8)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.9))
    t = np.linspace(0, np.pi / 2, 100)
    a.plot(np.cos(t), np.sin(t), color=C.light)
    a.plot(*np.outer(v1, [0, 1.25]), "--", color=C.blue)
    a.text(0.66, 1.12, "dominant\neigenvector", color=C.blue)
    for k, x in enumerate(xs[:5]):
        a.annotate("", x, xytext=(0, 0), arrowprops=dict(
            arrowstyle="-|>", color=C.orange, lw=2, shrinkA=0, shrinkB=0, alpha=0.35 + 0.16 * k))
        if k < 4:
            a.text(*(1.09 * x), f"$x_{k}$", color=C.orange, ha="center", va="center", fontsize=14)
    a.set(xlim=(-0.05, 1.3), ylim=(-0.08, 1.3), aspect="equal", xlabel="first component",
          ylabel="second component", title="Each multiplication turns the vector")
    k = np.arange(9)
    ratio = np.array([abs(v2 @ x) / abs(v1 @ x) for x in xs])
    lam_err = np.array([lam[1] - x @ A @ x for x in xs])
    b.semilogy(k, ratio, "o", color=C.orange, label="direction error")
    b.semilogy(k, ratio[0] * (lam[0] / lam[1]) ** k, "--", color=C.orange, lw=1.3, label=r"falls like $0.382^k$")
    b.semilogy(k, lam_err, "s", color=C.aqua, label="Rayleigh quotient error")
    b.semilogy(k, lam_err[4] * (lam[0] / lam[1]) ** (2.0 * (k - 4)), "--", color=C.aqua, lw=1.3,
               label=r"falls like $0.146^k$")
    b.set(xlabel="iteration k", ylabel="error", title="The eigenvalue converges twice as fast")
    b.legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "power_method_turning.svg")


def gap_and_failure():
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3))
    k = np.arange(61)
    for lam2, color in ((0.5, C.blue), (0.9, C.orange), (0.99, C.violet)):
        xs = iterate(np.diag([1.0, lam2]), np.ones(2), 60)
        a.semilogy(k, np.abs(xs[:, 1] / xs[:, 0]), color=color)
        a.text(*{0.5: (22, 2e-6), 0.9: (33, 0.1), 0.99: (42, 1.0)}[lam2], f"ratio {lam2}", color=color)
    a.set(xlabel="iteration k", ylabel="direction error", ylim=(1e-8, 5),
          title="A small gap means slow progress")
    deg = np.radians(50)
    cases = [(np.diag([1.0, -1.0]), C.orange, r"$\lambda=1,-1$: two values alternate"),
             (np.array([[np.cos(deg), -np.sin(deg)], [np.sin(deg), np.cos(deg)]]), C.violet,
              r"complex pair: keeps rotating")]
    for M, color, label in cases:
        xs = iterate(M, np.array([1.0, 0.5]), 20)
        angle = np.degrees(np.arctan2(xs[:, 1], xs[:, 0])) % 180
        b.plot(range(21), angle, "o-", ms=5, lw=1.2, color=color, label=label)
    b.set(xlabel="iteration k", ylabel="direction of iterate (degrees)", ylim=(-5, 235), xticks=range(0, 21, 5),
          yticks=[0, 45, 90, 135, 180], title="No dominant eigenvalue, no convergence")
    b.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "power_method_gap_and_failure.svg")


def shifts():
    M = np.array([[2.0, -1, 0], [-1, 2, -1], [0, -1, 2]])
    lam, V = np.linalg.eigh(M)
    grid = np.linspace(-0.4, 4.4, 385)
    start = np.array([1.0, 0.5, 0.2])
    count, found = [], []
    for s in grid:
        x, limit = start / np.linalg.norm(start), 1000
        target = V[:, np.argmin(abs(lam - s))]
        for k in range(1, limit + 1):
            x = np.linalg.solve(M - s * np.eye(3), x)
            x /= np.linalg.norm(x)
            if np.sqrt(max(0.0, 1 - (x @ target) ** 2)) < 1e-6:
                break
        count.append(k)
        found.append(np.argmin(abs(lam - x @ M @ x)))
    count, found = np.array(count), np.array(found)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    for i, (color, name) in enumerate(zip((C.blue, C.orange, C.aqua), ("0.586", "2", "3.414"))):
        ax.semilogy(grid[found == i], count[found == i], ".", ms=6, color=color, label=f"finds {name}")
        ax.axvline(lam[i], ls="--", color=color, lw=1.2, ymax=0.85)
    ax.set(xlabel=r"shift $\sigma$", ylabel="iterations to reach error $10^{-6}$", ylim=(0.8, 9000),
           title="The nearest eigenvalue wins, quickly unless there is a tie")
    ax.legend(loc="upper center", ncol=3)
    save(fig, __file__, "power_method_shifts.svg")


if __name__ == "__main__":
    turning()
    gap_and_failure()
    shifts()
