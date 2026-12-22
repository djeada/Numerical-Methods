"""Figures for linear_interpolation.md. Run: python plot_linear_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def one_segment():
    x = np.linspace(1.6, 3.4, 300)
    a, b, q = 2.0, 3.0, 2.5
    chord = np.log(a) + (x - a) * (np.log(b) - np.log(a))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axes[0]
    ax.plot(x, np.log(x), color=C.blue, label=r"$\ln x$")
    ax.plot([a, b], np.log([a, b]), "o-", color=C.orange, label="interpolant")
    ax.plot([q, q], [0.4, np.log([a, b]).mean()], ":", color=C.gray, lw=1.5)
    ax.plot(q, np.log([a, b]).mean(), "D", color=C.orange, mec="white")
    ax.annotate("estimate 0.8959", (q, 0.8959), xytext=(2.56, 0.72), color=C.orange,
                arrowprops=dict(arrowstyle="->", color=C.orange))
    ax.set(xlabel="x", ylabel="y", ylim=(0.4, 1.3), title="Halfway across, halfway up")
    ax.legend(loc="upper left")
    ax = axes[1]
    s = np.linspace(a, b, 300)
    ax.plot(s, np.log(s) - np.interp(s, [a, b], np.log([a, b])), color=C.red, label="actual error")
    ax.plot(s, (s - a) * (b - s) / 2 / a**2, "--", color=C.gray, label="bound with $M=1/4$")
    ax.plot(s, (s - a) * (b - s) / 2 / q**2, "--", color=C.violet, label="prediction with $f''(2.5)$")
    ax.set(xlabel="x", ylabel=r"$\ln x-L(x)$", ylim=(0, 0.043), title="The error is a small arch")
    ax.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "linear_interpolation_segment.svg")


def refinement():
    x = np.linspace(0, np.pi, 1000)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, n in zip(axes, (2, 4, 8)):
        nodes = np.linspace(0, np.pi, n + 1)
        y = np.interp(x, nodes, np.sin(nodes))
        ax.fill_between(x, y, np.sin(x), color=C.red, alpha=0.25, lw=0, label="error")
        ax.plot(x, np.sin(x), color=C.blue, label=r"$\sin x$")
        ax.plot(nodes, np.sin(nodes), "o-", color=C.orange, ms=5, label="interpolant")
        ax.set(xlabel="x", ylim=(0, 1.12), title=f"{n} intervals: error {np.max(np.sin(x) - y):.4f}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="lower center")
    fig.tight_layout()
    save(fig, __file__, "linear_interpolation_refinement.svg")


def convergence():
    t = np.linspace(0, 1, 400001)
    counts = 2 ** np.arange(1, 9)
    value, slope, root = [], [], []
    for n in counts:
        nodes = np.linspace(0, 1, n + 1)
        cell = np.minimum((t * n).astype(int), n - 1)
        y = np.sin(np.pi * nodes)
        value.append(np.max(np.abs(np.interp(t, nodes, y) - np.sin(np.pi * t))))
        slope.append(np.max(np.abs((np.diff(y) * n)[cell] - np.pi * np.cos(np.pi * t))))
        root.append(np.max(np.abs(np.interp(t, nodes, np.sqrt(nodes)) - np.sqrt(t))))
    h = 1 / counts
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(h, slope, "s-", color=C.violet, label=r"slope of $\sin\pi x$ (order 1)")
    ax.loglog(h, root, "o-", color=C.red, label=r"value of $\sqrt{x}$ (order 1/2)")
    ax.loglog(h, value, "o-", color=C.orange, label=r"value of $\sin\pi x$ (order 2)")
    ax.loglog(h, np.pi**2 * h**2 / 8, "--", color=C.gray, lw=1.5, label=r"bound $h^2\pi^2/8$")
    ax.set(xlabel="interval width h", ylabel="largest error on [0, 1]", ylim=(5e-6, 60),
           title="Smooth values converge fastest")
    ax.legend(loc="upper left", ncol=2, fontsize=9.5)
    save(fig, __file__, "linear_interpolation_convergence.svg")


if __name__ == "__main__":
    one_segment()
    refinement()
    convergence()
