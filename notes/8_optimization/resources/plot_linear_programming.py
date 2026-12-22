"""Figures for linear_programming.md. Run: python plot_linear_programming.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
import constrained_optimization.implementation.constrained_optimization as lp
from numviz import C, save, use_style

use_style()


def geometry():
    v = np.array([[0, 0], [4, 0], [3, 2], [0, 3.5]])
    x = np.linspace(-0.4, 5.6, 10)
    fig, ax = plt.subplots(figsize=(7.6, 5.4))
    ax.fill(*v.T, color=C.blue, alpha=0.14, lw=0)
    ax.plot(*np.vstack([v, v[:1]]).T, color=C.blue)
    for value in (10, 14, 20, 23):
        best = value == 23
        ax.plot(x, (value - 5 * x) / 4, "-" if best else "--", color=C.violet if best else C.gray, lw=2 if best else 1.1)
        ax.text((value + 4 * 0.2) / 5 + 0.05, -0.22, str(value), color=C.violet if best else C.gray)
    ax.plot(*v[:3].T, "o-", color=C.orange, ms=10, mec="white", lw=3)
    ax.plot(0, 3.5, "o", color=C.blue)
    for p, text, off in zip(v, ("start: 0", "pivot 1: 20", "pivot 2: 23", "14"),
                            ((8, 9), (-80, 9), (13, 3), (9, 5))):
        ax.annotate(text, p, xytext=off, textcoords="offset points")
    ax.set(xlim=(-0.3, 5.6), ylim=(-0.3, 4.65), xlabel="$x_1$", ylabel="$x_2$",
           title="Simplex walks along edges to the best corner")
    save(fig, __file__, "linear_programming_simplex_path.svg")


def shadow_price():
    b1 = np.linspace(0.05, 18, 200)
    val = [-lp.linear_programming([-5, -4], [[2, 1], [1, 2]], [b, 7])[1] for b in b1]
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ax.plot(b1, val, color=C.blue, lw=2.5)
    for b in (3.5, 14):
        ax.axvline(b, color=C.gray, ls=":", lw=1.3)
    ax.plot(8, 23, "o", color=C.orange, ms=10)
    ax.annotate("our problem: 23", (8, 23), xytext=(10, -14), textcoords="offset points", color=C.orange)
    for x, y, t in ((1.75, 32, "price 4"), (8.75, 32, "price 2"), (16, 32, "price 0")):
        ax.text(x, y, t, ha="center", color=C.ink)
    ax.set(xlabel="available amount of the first resource, $b_1$", ylabel="best objective value", ylim=(0, 38),
           title="The dual value is the slope of this curve")
    save(fig, __file__, "linear_programming_shadow_price.svg")


def pivots():
    count, original = [0], lp._pivot

    def counting(*args):
        count[0] += 1
        original(*args)

    def solve(c, A, b):
        count[0] = 0
        lp.linear_programming(c, A, b)
        return count[0]

    lp._pivot = counting
    rng, ns = np.random.default_rng(0), np.arange(2, 9)
    cube, typical = [], []
    for n in ns:
        A = np.array([[2 * 10.0 ** (i - j) if j < i else float(i == j) for j in range(n)] for i in range(n)])
        cube.append(solve(-(10.0 ** np.arange(n - 1, -1, -1)), A, 100.0 ** np.arange(n)))
        typical.append(np.mean([solve(-rng.uniform(0, 1, n), rng.uniform(0, 1, (n, n)), np.ones(n)) for _ in range(200)]))
    lp._pivot = original
    print("Klee-Minty", cube, "random", np.round(typical, 2))
    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    ax.semilogy(ns, cube, "o-", color=C.red, label="Klee-Minty cube")
    ax.semilogy(ns, typical, "o-", color=C.orange, label="random problems, mean of 200")
    ax.set(xlabel="number of variables n", ylabel="simplex pivots", title="Exponential in theory, short in practice")
    ax.legend()
    save(fig, __file__, "linear_programming_pivots.svg")


if __name__ == "__main__":
    geometry()
    shadow_price()
    pivots()
