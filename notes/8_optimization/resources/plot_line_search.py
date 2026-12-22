"""Figures for line_search.md. Run: python plot_line_search.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from numviz import C, save, use_style

use_style()


def stalling():
    k = np.arange(9)
    f = lambda x: x**2
    runs = [
        ("Steps too long: stuck near ±1", (-1.0) ** k * (1 + 0.5**k)),
        ("Steps too short: stuck near 1", 1 + 0.5**k),
    ]
    x = np.linspace(-2.2, 2.2, 300)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4), sharey=True)
    for ax, (title, xs) in zip(axes, runs):
        ax.plot(x, f(x), color=C.blue, label=r"$f(x)=x^2$")
        ax.plot(xs, f(xs), "o-", color=C.orange, lw=1.2, mec="white", label="iterates")
        ax.plot(0, 0, "*", color=C.ink, ms=13, label="minimum")
        for i in range(3):
            ax.annotate(f"$x_{i}$", (xs[i], f(xs[i])), xytext=(9, 3) if xs[i] > 0 else (-20, 3),
                        textcoords="offset points", color=C.gray)
        ax.set(title=title, xlabel="x")
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="upper center")
    fig.tight_layout()
    save(fig, __file__, "line_search_stalling.svg")


def conditions():
    # f = (x^2 + 10 y^2)/2 from (10, 1) along the negative gradient
    phi = lambda a: 55 - 200 * a + 550 * a**2
    slope, c1, c2 = -200, 0.3, 0.9
    a = np.linspace(0, 0.56, 300)
    armijo_max = -slope * (1 - c1) / 550
    short, long = (200 - c2 * 200) / 1100, (200 + c2 * 200) / 1100
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.axvspan(short, armijo_max, color=C.aqua, alpha=0.12, lw=0, label="both conditions hold")
    ax.plot(a, phi(a), color=C.blue, label=r"$\varphi(\alpha)$")
    ax.plot(a, 55 + slope * a, ":", color=C.gray, label="tangent, slope $-200$")
    ax.plot(a, 55 + c1 * slope * a, "--", color=C.violet, label="Armijo line, slope $-60$")
    ax.plot(0.5, phi(0.5), "X", color=C.red, ms=10, label=r"$\alpha=1/2$: rejected")
    ax.plot(0.25, phi(0.25), "o", color=C.orange, ms=9, label=r"$\alpha=1/4$: accepted")
    ax.set(ylim=(20, 125), xlim=(0, 0.56), xlabel=r"step length $\alpha$", ylabel=r"$\varphi(\alpha)$",
           title="A step is accepted when it lands below the Armijo line")
    ax.legend(loc="upper left", bbox_to_anchor=(0.02, 1.0))
    save(fig, __file__, "line_search_conditions.svg")
    assert armijo_max < long


def globalization():
    f = lambda x: np.sqrt(1 + x**2)
    pure, damped = [1.5], [1.5]
    for _ in range(2):
        pure.append(-pure[-1] ** 3)
    for _ in range(6):
        x = damped[-1]
        p, a, slope = -(x**3) - x, 1.0, x / f(x)
        while f(x + a * p) > f(x) + 1e-4 * a * slope * p:
            a /= 2
        damped.append(x + a * p)
    x = np.linspace(-4, 4, 300)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4), sharey=True)
    for ax, xs, color, title in (
        (axes[0], pure, C.red, "Full Newton steps fly apart"),
        (axes[1], damped, C.orange, "Halving the first step is enough"),
    ):
        ax.plot(x, f(x), color=C.blue, label=r"$\sqrt{1+x^2}$")
        ax.plot(xs, [f(v) for v in xs], "o-", color=color, lw=1.3, mec="white", label="Newton iterates")
        for i, v in enumerate(xs[:4]):
            if abs(v) < 4:
                ax.annotate(f"$x_{i}$", (v, f(v)), xytext=(8 if v > 0 else -19, -11),
                            textcoords="offset points", color=C.gray)
        ax.set(title=title, xlabel="x", xlim=(-4, 4), ylim=(0.8, 4.2))
    axes[0].annotate("$x_2=38.4$, off the chart", (3.9, 3.62), xytext=(-1.7, 3.9), color=C.red)
    axes[0].set_ylabel("f(x)")
    axes[1].legend(loc="upper center")
    fig.tight_layout()
    save(fig, __file__, "line_search_globalization.svg")


if __name__ == "__main__":
    stalling()
    conditions()
    globalization()
