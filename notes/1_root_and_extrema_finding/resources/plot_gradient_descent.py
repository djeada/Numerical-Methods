"""Figures for gradient_descent.md. Run: python plot_gradient_descent.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import BLUES, C, save, use_style

use_style()


def descend(grad, x, rate, steps):
    path = [np.array(x, float)]
    for _ in range(steps):
        path.append(path[-1] - rate * grad(path[-1]))
    return np.array(path)


def step_sizes():
    fig, axes = plt.subplots(1, 4, figsize=(12.4, 3.6), sharey=True)
    x = np.linspace(-9, 9, 300)
    cases = [(0.1, "creeps in"), (0.45, "nearly ideal"), (0.9, "overshoots"),
             (1.05, "diverges")]
    for ax, (rate, verdict) in zip(axes, cases):
        p = descend(lambda x: 2 * x, 5.0, rate, 8)
        colour = C.red if rate > 1 else C.orange
        ax.plot(x, x**2, color=C.blue)
        ax.plot(p, p**2, "o-", color=colour, lw=1.3, ms=6, mec="white")
        ax.annotate("start", (5, 25), xytext=(8, -4), textcoords="offset points", color=C.gray)
        ax.set(title=f"α = {rate}: {verdict}", xlabel="x", ylim=(-4, 80), xlim=(-9, 11))
        ax.title.set_fontsize(11)
    axes[0].set_ylabel(r"$f(x)=x^2$")
    fig.tight_layout()
    save(fig, __file__, "gradient_step_sizes.svg")


def zigzag():
    kappa = 10.0
    x, y = np.meshgrid(np.linspace(-3, 11, 200), np.linspace(-2.6, 2.6, 200))
    z = 0.5 * (x**2 + kappa * y**2)
    fig, axes = plt.subplots(3, 1, figsize=(7.8, 8.4), sharex=True)
    cases = [(1 / 10, "α = 1/L = 0.1: first across the valley, then slowly along it", 14),
             (2 / 11, "α = 2/(L+μ) = 0.182: fastest fixed step, zigzagging", 14),
             (0.205, "α = 0.205, just above 2/L: leaves the valley", 33)]
    for ax, (rate, title, steps) in zip(axes, cases):
        p = descend(lambda v: v * [1, kappa], [10.0, 1.0], rate, steps)
        ax.contour(x, y, z, levels=np.geomspace(0.5, 80, 9), cmap=BLUES, linewidths=1)
        ax.plot(p[:, 0], p[:, 1], "o-", ms=4.5, lw=1.3, color=C.red if rate > 0.2 else C.orange)
        ax.plot(0, 0, "*", color=C.ink, ms=12)
        ax.set(title=title, ylabel="y", xlim=(-3, 11), ylim=(-2.6, 2.6))
        ax.title.set_fontsize(11.5)
        ax.grid(False)
    axes[-1].set_xlabel("x")
    fig.tight_layout()
    save(fig, __file__, "gradient_zigzag.svg")


def conditioning():
    fig, ax = plt.subplots()
    for kappa, colour in ((2, C.blue), (10, C.orange), (100, C.violet)):
        p = descend(lambda v: v * [1, kappa], [10.0, 1.0], 2 / (1 + kappa), 200)
        size = np.linalg.norm(p * [1, kappa], axis=1)
        ax.semilogy(size / size[0], color=colour, label=f"κ = {kappa}")
    ax.set(xlabel="iteration k", ylabel="gradient norm, relative to start", ylim=(1e-8, 2),
           title="Even the best fixed step slows down as κ grows")
    ax.legend(loc="center right", bbox_to_anchor=(1, 0.6))
    save(fig, __file__, "gradient_conditioning.svg")


def saddle():
    def grad(v):
        return np.array([v[0], v[1] ** 3 - v[1]])

    x, y = np.meshgrid(np.linspace(-1.3, 1.3, 200), np.linspace(-1.6, 1.6, 200))
    z = x**2 / 2 + y**4 / 4 - y**2 / 2
    fig, ax = plt.subplots(figsize=(6.6, 5.2))
    ax.contour(x, y, z, levels=np.linspace(-0.24, 0.9, 14), cmap=BLUES, linewidths=1)
    for start, colour, label in (((1, 0.0), C.red, "start (1, 0): stops at the saddle"),
                                 ((1, 0.05), C.orange, "start (1, 0.05): finds a minimum")):
        p = descend(grad, start, 0.1, 200)
        ax.plot(p[:, 0], p[:, 1], "o-", ms=4, lw=1.2, color=colour, label=label)
    ax.plot([0, 0], [1, -1], "*", color=C.ink, ms=13, ls="none", label="minima")
    ax.plot(0, 0, "X", color=C.red, ms=10)
    ax.set(xlabel="x", ylabel="y", title="A zero gradient need not be a minimum")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11))
    ax.grid(False)
    save(fig, __file__, "gradient_saddle.svg")


if __name__ == "__main__":
    step_sizes()
    zigzag()
    conditioning()
    saddle()
