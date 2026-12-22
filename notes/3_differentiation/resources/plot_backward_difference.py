"""Figures for backward_difference.md. Run: python plot_backward_difference.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def backward(f, x, h):
    return (f(x) - f(x - h)) / h


def coffee(t):
    return 20 + 70 * np.exp(-t / 10)


def coffee_rate(t):
    return -7 * np.exp(-t / 10)


def secants():
    t0 = 5.0
    t = np.linspace(0, 9, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, h in zip(axes, (4.0, 2.0, 1.0)):
        q = backward(coffee, t0, h)
        ax.plot(t[t <= t0], coffee(t[t <= t0]), color=C.blue, label="temperature so far")
        ax.plot(t[t >= t0], coffee(t[t >= t0]), ":", color=C.blue, label="not yet measured")
        ax.plot(t, coffee(t0) + coffee_rate(t0) * (t - t0), "--", color=C.gray, lw=1.5, label="tangent")
        ax.plot(t, coffee(t0) + q * (t - t0), color=C.orange, label="secant")
        ax.plot([t0 - h, t0], coffee(np.array([t0 - h, t0])), "o", color=C.orange, mec="white")
        ax.set(title=f"h = {h:g} min: slope {q:.3f}", xlabel="time t (min)", ylim=(40, 95))
    axes[0].set_ylabel("temperature (°C)")
    axes[0].legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "backward_difference_secants.svg")


def delay():
    x = np.linspace(0, 2 * np.pi, 400)
    h = 1.0
    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    ax.plot(x, np.cos(x), color=C.blue, label=r"exact derivative of $\sin x$")
    ax.plot(x, backward(np.sin, x, h), color=C.orange, label="backward difference, h = 1")
    ax.annotate(
        "", (np.pi / 2 + h / 2, 0), xytext=(np.pi / 2, 0), arrowprops=dict(arrowstyle="->", color=C.ink, lw=1.5)
    )
    ax.annotate("late by h/2", (np.pi / 2 + h / 4, 0), xytext=(2.6, 0.35), color=C.ink,
                arrowprops=dict(arrowstyle="-", color=C.gray))
    ax.set(xlabel="x", ylabel="slope", title="The backward difference runs half a step late", ylim=(-1.15, 1.6))
    ax.legend(loc="upper center", ncol=2)
    save(fig, __file__, "backward_difference_delay.svg")


def rounded_sensor():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    grid = np.linspace(2, 10, 200)
    for ax, h in zip(axes, (0.01, 0.1, 0.7)):
        t = np.arange(2, 10, 0.05)
        reading = lambda s: np.round(coffee(s), 1)
        ax.plot(t, backward(reading, t, h), ".", ms=4, color=C.orange, label="from rounded readings")
        ax.plot(grid, coffee_rate(grid), color=C.blue, label="exact rate")
        ax.set(title=f"h = {h:g} min", xlabel="time t (min)")
    axes[0].set_ylabel("rate (°C per min)")
    axes[2].legend(loc="lower right")
    fig.tight_layout()
    save(fig, __file__, "backward_difference_rounded_sensor.svg")


if __name__ == "__main__":
    secants()
    delay()
    rounded_sensor()
