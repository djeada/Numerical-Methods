"""Figures for newton_polynomial.md. Run: python plot_newton_polynomial.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style
from verify_examples import divided_differences, leja_order, newton_eval

use_style()


def appending_points():
    nodes, values = np.array([0.0, 1.0, 2.0, 4.0]), np.array([1.0, 3.0, 2.0, 5.0])
    a = divided_differences(nodes, values)
    x = np.linspace(-0.3, 4.3, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    for ax, k in zip(axes, (1, 2, 3)):
        old, new = newton_eval(nodes[:k], a[:k], x), newton_eval(nodes[: k + 1], a[: k + 1], x)
        ax.plot(x, old, "--", color=C.gray, lw=1.5, label="before")
        ax.plot(x, new, color=C.orange, label="after")
        miss = newton_eval(nodes[:k], a[:k], nodes[k])
        ax.plot([nodes[k]] * 2, [miss, values[k]], color=C.red, lw=2, label="discrepancy")
        ax.plot(nodes[:k], values[:k], "o", color=C.ink, zorder=5)
        ax.plot(nodes[k], values[k], "o", color=C.red, mec="white", ms=9, zorder=5)
        ax.set(xlabel="x", ylim=(-10, 11.5), title=f"Add ({nodes[k]:g}, {values[k]:g}): $a_{k}$ = {a[k]:.4g}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "newton_appending_points.svg")


def next_term():
    nodes = np.array([2.0, 3, 4, 1, 5, 6, 7, 8])
    a, q = divided_differences(nodes, np.log(nodes)), 2.5
    terms = [abs(a[k] * np.prod(q - nodes[:k])) for k in range(1, 8)]
    errors = [abs(newton_eval(nodes[:k], a[:k], q) - np.log(q)) for k in range(1, 8)]
    fig, ax = plt.subplots()
    ax.semilogy(range(1, 8), errors, "o-", color=C.red, label="true error with k points")
    ax.semilogy(range(1, 8), terms, "s--", color=C.orange, label="size of the next term")
    ax.set(xlabel="number of points k", ylabel="size", title="The next Newton term tracks the error")
    ax.legend()
    save(fig, __file__, "newton_error_estimate.svg")


def ordering():
    x = np.linspace(-1, 1, 2001)
    counts = np.arange(5, 82, 4)
    error = {"left to right": [], "Leja order": []}
    for m in counts:
        nodes = np.sort(np.cos((2 * np.arange(m) + 1) * np.pi / (2 * m)))
        for name, z in (("left to right", nodes), ("Leja order", leja_order(nodes))):
            p = newton_eval(z, divided_differences(z, np.exp(z)), x)
            error[name].append(np.abs(p - np.exp(x)).max())
    fig, ax = plt.subplots()
    ax.semilogy(counts, error["left to right"], "o-", ms=5, color=C.red, label="left to right")
    ax.semilogy(counts, error["Leja order"], "s-", ms=5, color=C.aqua, label="Leja order")
    ax.set(xlabel="number of Chebyshev nodes", ylabel=r"largest error for $e^x$",
           title="Same nodes, same polynomial, different order")
    ax.legend(loc="upper left")
    save(fig, __file__, "newton_node_order.svg")


if __name__ == "__main__":
    appending_points()
    next_term()
    ordering()
