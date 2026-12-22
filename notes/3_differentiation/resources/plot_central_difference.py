"""Figures for central_difference.md. Run: python plot_central_difference.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def forward(f, x, h):
    return (f(x + h) - f(x)) / h


def backward(f, x, h):
    return (f(x) - f(x - h)) / h


def central(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


def second(f, x, h):
    return (f(x + h) - 2 * f(x) + f(x - h)) / h**2


def richardson(f, x, h):
    return (4 * central(f, x, h / 2) - central(f, x, h)) / 3


def cancellation():
    x0, h = 2.0, 1.0
    x = np.linspace(0.6, 3.8, 300)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.3))
    ax.plot(x, np.log(x), color=C.blue, label=r"$\ln x$")
    ax.plot(x, np.log(x0) + (x - x0) / 2, "--", color=C.gray, lw=1.5, label="tangent, slope 0.5")
    l, m, r = x0 - h, x0, x0 + h
    ax.plot([l, r], np.log([l, r]), color=C.orange, label=f"central, slope {central(np.log, x0, h):.3f}")
    ax.plot([m, r], np.log([m, r]), color=C.aqua, lw=1.5, label=f"forward, slope {forward(np.log, x0, h):.3f}")
    ax.plot([l, m], np.log([l, m]), color=C.violet, lw=1.5, label=f"backward, slope {backward(np.log, x0, h):.3f}")
    ax.plot([l, m, r], np.log([l, m, r]), "o", color=C.ink, ms=6, mec="white")
    ax.set(xlabel="x", ylabel="f(x)", title="The long chord is nearly parallel to the tangent")
    ax.legend(loc="lower right")

    steps = np.linspace(0.02, 1.0, 100)
    for rule, color, label in (
        (backward, C.violet, "backward"),
        (forward, C.aqua, "forward"),
        (central, C.orange, "central"),
    ):
        bx.plot(steps, rule(np.log, x0, steps) - 0.5, color=color, label=label)
    bx.axhline(0, color=C.gray, lw=1)
    bx.set(xlabel="step h", ylabel="signed error", title="Opposite errors average to almost nothing")
    bx.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "central_difference_cancellation.svg")


def error_vs_step():
    h = np.logspace(-9, -0.1, 220)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for rule, color, label in (
        (forward, C.aqua, "forward"),
        (central, C.orange, "central"),
        (richardson, C.violet, "Richardson"),
    ):
        ax.loglog(h, np.maximum(np.abs(rule(np.log, 2.0, h) - 0.5), 1e-16), ".", ms=4, color=color, label=label)
    ax.loglog(h, h**2 / 24, "--", color=C.gray, lw=1.2, label=r"$h^2/24$")
    ax.set(ylim=(1e-16, 1e2), xlabel="step h", ylabel="absolute error", title="First derivative of ln x at 2")
    ax.legend(loc="upper left", ncol=2, markerscale=2.5)
    bx.loglog(h, np.maximum(np.abs(second(np.log, 2.0, h) + 0.25), 1e-16), ".", ms=4, color=C.orange, label="three-point stencil")
    tail = h[h > 1e-5]
    bx.loglog(tail, tail**2 / 32, "--", color=C.gray, lw=1.2, label=r"truncation $h^2/32$")
    bx.loglog(h, 4 * 1.1e-16 * np.log(2) / h**2, "--", color=C.red, lw=1.2, label=r"roundoff bound $4\delta/h^2$")
    bx.set(xlabel="step h", title="Second derivative: noise grows faster")
    bx.legend(loc="lower left", markerscale=2.5)
    fig.tight_layout()
    save(fig, __file__, "central_difference_error_vs_step.svg")


def sawtooth():
    n = np.arange(13)
    y = (-1.0) ** n
    d = (y[2:] - y[:-2]) / 2
    fig, ax = plt.subplots(figsize=(7.4, 4))
    ax.plot(n, y, "o-", color=C.blue, lw=1.5, label="samples, spacing 1")
    ax.plot(n[1:-1], y[1:-1] - y[:-2], "s", color=C.violet, ms=6, label="backward difference")
    ax.plot(n[1:-1], d, "o", color=C.orange, label="central difference")
    ax.set(xlabel="sample number", ylabel="value or slope", ylim=(-2.4, 3.6), title="A central difference cannot see a sawtooth")
    ax.legend(loc="upper center", ncol=3, fontsize=10, columnspacing=1.0, handletextpad=0.4)
    save(fig, __file__, "central_difference_sawtooth.svg")


if __name__ == "__main__":
    cancellation()
    error_vs_step()
    sawtooth()
