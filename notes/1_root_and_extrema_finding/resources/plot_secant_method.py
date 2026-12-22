"""Figures for secant_method.md. Run: python plot_secant_method.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def square(x):
    return x**2 - 2


def secant(f, a, b, steps):
    xs = [a, b]
    for _ in range(steps):
        p, q = xs[-2:]
        xs.append(q - f(q) * (q - p) / (f(q) - f(p)))
    return np.array(xs)


def steps():
    xs = secant(square, 1.0, 2.0, 3)
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.9))
    windows = [((0.9, 2.1), (-1.4, 2.4)), ((1.25, 2.1), (-0.6, 2.4)), ((1.32, 1.43), (-0.26, 0.07))]
    for n, (ax, (xlim, ylim)) in enumerate(zip(axes, windows)):
        p, q, new = xs[n : n + 3]
        x = np.linspace(*xlim, 200)
        ax.axhline(0, color=C.gray, lw=1)
        ax.plot(x, square(x), color=C.blue, label=r"$x^2-2$")
        slope = (square(q) - square(p)) / (q - p)
        ax.plot(x, square(q) + slope * (x - q), color=C.orange, label="secant")
        ax.plot([p, q], [square(p), square(q)], "o", color=C.orange, mec="white")
        ax.plot(new, 0, "o", color=C.orange, mfc="white", mew=2)
        ax.plot(np.sqrt(2), 0, "|", color=C.ink, ms=16, mew=2, label=r"root $\sqrt{2}$")
        ax.set(xlim=xlim, ylim=ylim, xlabel="x", title=f"$x_{n + 2}$ = {new:.5f}")
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "secant_steps.svg")


def race():
    root = np.sqrt(2)
    s = np.abs(secant(square, 1.0, 2.0, 5) - root)
    x = [1.0]
    for _ in range(4):
        x.append(x[-1] - square(x[-1]) / (2 * x[-1]))
    n = np.abs(np.array(x) - root)
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.2), sharey=True)
    axes[0].semilogy(np.arange(5), n, "o-", color=C.aqua, label="Newton")
    axes[0].semilogy(np.arange(6), s[1:], "o-", color=C.orange, label="secant")
    axes[0].set(xlabel="updates performed", ylabel=r"error $|x_n-\sqrt{2}|$",
                title="Per step, Newton wins")
    axes[1].semilogy(2 * np.arange(5), n, "o-", color=C.aqua, label=r"Newton: $f$ and $f'$")
    axes[1].semilogy(np.arange(2, 7), s[2:], "o-", color=C.orange, label=r"secant: $f$ only")
    axes[1].set(xlabel="evaluations spent", title="Per evaluation, the secant method wins")
    for ax in axes:
        ax.legend(loc="lower left")
        ax.set_ylim(1e-13, 3)
    fig.tight_layout()
    save(fig, __file__, "secant_vs_newton.svg")


def runaway():
    def f(x):
        return x * np.exp(-x)

    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    x = np.linspace(-0.25, 9, 400)
    ax.axhline(0, color=C.gray, lw=1)
    ax.plot(x, f(x), color=C.blue, label=r"$x e^{-x}$")
    xs = secant(f, 2.0, 3.0, 5)
    for n in range(4):
        line = np.array([xs[n], xs[n + 2]])
        ax.plot(line, [f(xs[n]), 0], color=C.red, lw=1.5,
                label="secant lines" if n == 0 else None)
        ax.plot(xs[n], f(xs[n]), "o", color=C.red, mec="white")
        ax.plot(xs[n + 2], 0, "o", color=C.red, mfc="white", mew=1.8)
    ax.annotate("the only root", (0, 0), xytext=(0.25, -0.13), color=C.gray,
                arrowprops=dict(arrowstyle="->", color=C.gray))
    ax.text(xs[0] + 0.1, f(xs[0]) + 0.02, "$x_0$", color=C.red)
    ax.text(xs[1] + 0.1, f(xs[1]) + 0.02, "$x_1$", color=C.red)
    for n in range(2, 6):
        ax.text(xs[n], -0.035, f"$x_{n}$", color=C.red, ha="center", va="top")
    ax.set(xlabel="x", ylabel="f(x)", ylim=(-0.17, 0.42),
           title="Starting beyond the peak, the iterates run away")
    ax.legend(loc="upper right")
    save(fig, __file__, "secant_runaway.svg")


if __name__ == "__main__":
    steps()
    race()
    runaway()
