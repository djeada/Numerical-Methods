"""Figures for convex_optimization.md. Run: python plot_convex_optimization.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from numviz import C, save, use_style

use_style()


def inequalities():
    f = lambda x: x**2 / 4 + np.exp(-x)
    d = lambda x: x / 2 - np.exp(-x)
    x = np.linspace(-1.7, 4.2, 300)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), sharey=True)
    a, b, t = -1.0, 3.5, 0.6
    m = (1 - t) * a + t * b
    axes[0].plot(x, f(x), color=C.blue, label="f")
    axes[0].plot([a, b], [f(a), f(b)], "o-", color=C.orange, label="chord")
    axes[0].plot([m, m], [f(m), (1 - t) * f(a) + t * f(b)], color=C.gray, lw=1.5)
    axes[0].plot(m, (1 - t) * f(a) + t * f(b), "s", color=C.orange)
    axes[0].plot(m, f(m), "s", color=C.blue)
    axes[0].set(title="Every chord lies above", xlabel="x", ylabel="f(x)", ylim=(-0.7, 5.5))
    axes[0].legend(loc="upper center")
    axes[1].plot(x, f(x), color=C.blue)
    for p, c in ((-0.8, C.aqua), (0.6, C.orange), (2.8, C.violet)):
        axes[1].plot(x, f(p) + d(p) * (x - p), color=c, lw=1.5)
        axes[1].plot(p, f(p), "o", color=c)
    axes[1].set(title="Every tangent lies below", xlabel="x")
    fig.tight_layout()
    save(fig, __file__, "convex_chord_and_tangent.svg")


def sets():
    X, Y = np.meshgrid(np.linspace(-2.4, 2.4, 300), np.linspace(-2.4, 2.4, 300))
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5), sharey=True)
    t = np.linspace(0, 2 * np.pi, 300)

    ax, c = axes[0], np.array([2.0, 1.0])
    ax.contour(X, Y, (X - c[0]) ** 2 + (Y - c[1]) ** 2, levels=np.linspace(0.3, 4.2, 9) ** 2, colors=C.light, linewidths=1)
    ax.fill(np.cos(t), np.sin(t), color=C.blue, alpha=0.2, lw=0)
    ax.plot(np.cos(t), np.sin(t), color=C.blue)
    s = c / np.linalg.norm(c)
    ax.annotate("", s + 0.45 * (c - s), xytext=s, arrowprops=dict(arrowstyle="->", color=C.orange, lw=2))
    ax.text(1.18, 1.0, r"$-\nabla f$", color=C.orange, ha="center")
    tangent = np.array([-s[1], s[0]])
    ax.plot(*np.array([s - 1.3 * tangent, s + 1.3 * tangent]).T, "--", color=C.gray, lw=1.5)
    ax.plot(*s, "o", color=C.orange, ms=9)
    ax.set(title="Convex set: one constrained minimum", xlabel="x", ylabel="y")

    ax = axes[1]
    ax.set_facecolor("#d6e6f9")
    ax.contour(X, Y, (X - 0.2) ** 2 + Y**2, levels=np.linspace(0.3, 3.3, 9) ** 2, colors="#aab7c7", linewidths=1)
    ax.fill(np.cos(t), 2 * np.sin(t), color="white", zorder=2)
    ax.plot(np.cos(t), 2 * np.sin(t), color=C.blue, zorder=3)
    ax.plot(1, 0, "o", color=C.orange, ms=9, zorder=4)
    ax.plot(-1, 0, "o", color=C.red, ms=9, zorder=4)
    ax.text(1.12, 0.12, "f = 0.64", color=C.ink, zorder=5)
    ax.text(-1.12, 0.12, "f = 1.44", color=C.ink, ha="right", zorder=5)
    ax.text(0, 0.5, "forbidden", color=C.gray, ha="center", zorder=5)
    ax.set(title="Hole in the set: a false minimum appears", xlabel="x")
    for ax in axes:
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set(xlim=(-2.4, 2.4), ylim=(-2.4, 2.4))
    fig.tight_layout()
    save(fig, __file__, "convex_sets_matter.svg")


def rate():
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    f = lambda x: x**2 / 2 + np.logaddexp(x, -x) - np.log(2)
    d = lambda x: x + np.tanh(x)
    x, p = np.linspace(-3, 3, 300), 1.2
    lin = f(p) + d(p) * (x - p)
    ax = axes[0]
    ax.fill_between(x, lin + (x - p) ** 2 / 2, lin + (x - p) ** 2, color=C.light, alpha=0.6, lw=0)
    ax.plot(x, f(x), color=C.blue, label="f")
    ax.plot(x, lin + (x - p) ** 2 / 2, "--", color=C.aqua, lw=1.5, label=r"lower bound, $\mu=1$")
    ax.plot(x, lin + (x - p) ** 2, "--", color=C.violet, lw=1.5, label="upper bound, $L=2$")
    ax.plot(p, f(p), "o", color=C.ink)
    ax.set(ylim=(-1.6, 7.5), xlabel="x", ylabel="f(x)", title="f is trapped between two parabolas")
    ax.legend(loc="upper center")
    ax = axes[1]
    k = np.arange(201)
    for kappa, color in ((4, C.aqua), (20, C.orange), (100, C.violet)):
        lam = np.array([1.0, kappa])
        e, gap = np.array([1.0, 1 / np.sqrt(kappa)]), []
        for _ in k:
            gap.append(0.5 * np.sum(lam * e**2))
            e = e - lam * e / kappa
        ax.semilogy(k, gap, color=color, label=rf"$\kappa={kappa}$")
        ax.semilogy(k, (1 - 1 / kappa) ** k, ":", color=color, lw=1.5)
    ax.set(ylim=(1e-12, 2), xlabel="gradient steps of length 1/L", ylabel=r"$f(x_k)-f^*$",
           title="A larger condition number means a slower descent")
    ax.legend(loc="lower right")
    fig.tight_layout()
    save(fig, __file__, "convex_strong_and_smooth.svg")


if __name__ == "__main__":
    inequalities()
    sets()
    rate()
