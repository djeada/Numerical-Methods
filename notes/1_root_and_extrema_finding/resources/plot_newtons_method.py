"""Figures for newtons_method.md. Run: python plot_newtons_method.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def newton(f, df, x, steps):
    xs = [x]
    for _ in range(steps):
        xs.append(xs[-1] - f(xs[-1]) / df(xs[-1]))
    return np.array(xs)


def square(x):
    return x**2 - 2


def tangents():
    xs = newton(square, lambda x: 2 * x, 1.0, 3)
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    windows = [((0.8, 1.7), (-1.4, 0.9)), ((1.395, 1.51), (-0.06, 0.29))]
    for n, (ax, (xlim, ylim)) in enumerate(zip(axes, windows)):
        x = np.linspace(*xlim, 200)
        ax.axhline(0, color=C.gray, lw=1)
        ax.plot(x, square(x), color=C.blue, label=r"$x^2-2$")
        t = np.linspace(*xlim, 2)
        ax.plot(t, square(xs[n]) + 2 * xs[n] * (t - xs[n]), color=C.orange, label="tangent")
        ax.plot([xs[n]] * 2, [0, square(xs[n])], ":", color=C.gray, lw=1.4)
        ax.plot(xs[n], square(xs[n]), "o", color=C.orange, mec="white")
        ax.plot(xs[n + 1], 0, "o", color=C.orange, mfc="white", mew=2)
        ax.plot(np.sqrt(2), 0, "|", color=C.ink, ms=16, mew=2, label=r"root $\sqrt{2}$")
        ax.set(xlim=xlim, ylim=ylim, xlabel="x",
               title=f"step {n + 1}: from {xs[n]:.4g} to {xs[n + 1]:.5g}")
        ax.legend(loc="upper left")
    axes[0].set_ylabel("f(x)")
    fig.tight_layout()
    save(fig, __file__, "newton_tangents.svg")


def convergence():
    def f(x):
        return x * (x - 1) ** 2

    def df(x):
        return (x - 1) * (3 * x - 1)

    simple = np.abs(newton(square, lambda x: 2 * x, 1.0, 4) - np.sqrt(2))
    double = np.abs(newton(f, df, 2.0, 12) - 1)
    fixed = np.abs(newton(lambda x: 2 * f(x), df, 2.0, 4) - 1)
    fig, ax = plt.subplots()
    ax.semilogy(double, "o-", color=C.red, label=r"double root of $x(x-1)^2$")
    ax.semilogy(fixed, "s-", color=C.aqua, label="same root, step doubled")
    ax.semilogy(simple, "o-", color=C.orange, label=r"simple root of $x^2-2$")
    ax.set(xlabel="iteration n", ylabel=r"error $|x_n-r|$", ylim=(1e-13, 30),
           title="A double root costs Newton its speed")
    ax.legend(loc="lower right")
    save(fig, __file__, "newton_convergence.svg")


def failures():
    fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.3))
    ax = axes[0]
    x = np.linspace(-2.1, 1.7, 300)
    ax.plot(x, x**3 - 2 * x + 2, color=C.blue)
    ax.plot([0, 1], [2, 0], color=C.red)
    ax.plot([1, 0], [1, 0], color=C.red)
    ax.plot([0, 0], [0, 2], ":", color=C.gray)
    ax.plot([1, 1], [0, 1], ":", color=C.gray)
    ax.plot([0, 1], [2, 1], "o", color=C.red, mec="white")
    ax.annotate("the real root\nis over here", (-1.769, 0), xytext=(-1.45, -2.2),
                color=C.gray, arrowprops=dict(arrowstyle="->", color=C.gray))
    ax.set(title=r"$x^3-2x+2$: trapped between 0 and 1", ylim=(-3.5, 4.2), ylabel="f(x)")
    ax = axes[1]
    xs = newton(np.arctan, lambda x: 1 / (1 + x**2), 1.45, 4)
    x = np.linspace(-4, 9.5, 400)
    ax.plot(x, np.arctan(x), color=C.blue)
    for n in range(4):
        ax.plot([xs[n]] * 2, [0, np.arctan(xs[n])], ":", color=C.gray, lw=1.4)
        ax.plot([xs[n], xs[n + 1]], [np.arctan(xs[n]), 0], color=C.red, lw=1.6)
        ax.plot(xs[n], np.arctan(xs[n]), "o", color=C.red, mec="white")
    ax.annotate("$x_0=1.45$", (1.45, np.arctan(1.45)), xytext=(1.5, 1.6), color=C.red,
                arrowprops=dict(arrowstyle="->", color=C.red))
    ax.annotate("$x_4=8.68$", (xs[4], 0), xytext=(7.0, -0.6), color=C.red,
                arrowprops=dict(arrowstyle="->", color=C.red))
    ax.set(title=r"$\arctan x$: every step overshoots more", ylim=(-1.8, 2.1))
    for ax in axes:
        ax.axhline(0, color=C.gray, lw=1)
        ax.set_xlabel("x")
    fig.tight_layout()
    save(fig, __file__, "newton_failures.svg")


def basins():
    """Colour each complex starting point by the root it reaches; red means none."""
    cases = [
        (np.array([1, 0, 0, -1.0]), r"$z^3-1$", 1.6),
        (np.array([1, 0, -2, 2.0]), r"$z^3-2z+2$", 2.2),
    ]
    palette = [C.blue, C.aqua, C.yellow]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.2))
    for ax, (p, name, r) in zip(axes, cases):
        s = np.linspace(-r, r, 600)
        z = s[None, :] + 1j * s[:, None]
        with np.errstate(all="ignore"):
            for _ in range(60):
                z = z - np.polyval(p, z) / np.polyval(np.polyder(p), z)
        image = np.ones(z.shape + (3,)) * plt.matplotlib.colors.to_rgb(C.red)
        roots = np.roots(p)
        for root, colour in zip(roots, palette):
            image[np.abs(z - root) < 1e-6] = plt.matplotlib.colors.to_rgb(colour)
        ax.imshow(image, extent=(-r, r, -r, r), origin="lower", interpolation="nearest")
        ax.plot(roots.real, roots.imag, "o", color="white", mec=C.ink, ms=8)
        ax.grid(False)
        ax.set(xlabel=r"Re $z_0$", title=f"Where Newton ends up: {name}")
    axes[0].set_ylabel(r"Im $z_0$")
    fig.tight_layout()
    save(fig, __file__, "newton_basins.png")


if __name__ == "__main__":
    tangents()
    convergence()
    failures()
    basins()
