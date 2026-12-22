"""Figures for differentiation.md. Run: python plot_differentiation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import savgol_filter

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def c(t):
    return 10 * t * np.exp(-t / 2)


def dc(t):
    return 10 * np.exp(-t / 2) * (1 - t / 2)


def forward(f, x, h):
    return (f(x + h) - f(x)) / h


def backward(f, x, h):
    return (f(x) - f(x - h)) / h


def central(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


def three_point(f, x, h):
    return (-3 * f(x) + 4 * f(x + h) - f(x + 2 * h)) / (2 * h)


def richardson(f, x, h):
    return (4 * central(f, x, h / 2) - central(f, x, h)) / 3


def three_secants():
    t0, h = 1.0, 0.5
    t = np.linspace(0, 2.1, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    for ax, name, rule, ends in zip(
        axes,
        ("Backward", "Central", "Forward"),
        (backward, central, forward),
        ((t0 - h, t0), (t0 - h, t0 + h), (t0, t0 + h)),
    ):
        slope = rule(c, t0, h)
        ends = np.array(ends)
        wide = np.array([ends[0] - 0.3, ends[1] + 0.3])
        ax.plot(t, c(t), color=C.blue, label="concentration")
        ax.plot(t, c(t0) + dc(t0) * (t - t0), "--", color=C.gray, lw=1.5, label="tangent, slope 3.03")
        ax.plot(wide, c(ends[0]) + slope * (wide - ends[0]), color=C.orange, label="secant")
        ax.plot(ends, c(ends), "o", color=C.orange, mec="white")
        ax.plot(t0, c(t0), "o", color=C.ink, ms=5)
        ax.set(title=f"{name}: slope {slope:.2f}", xlabel="time t (hours)", ylim=(0, 10))
    axes[0].set_ylabel("concentration (mg/l)")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "differentiation_three_secants.svg")


def error_comparison():
    h = np.logspace(-9, 0, 200)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    for rule, color, label in (
        (forward, C.orange, "forward, order 1"),
        (three_point, C.yellow, "three-point forward, order 2"),
        (central, C.aqua, "central, order 2"),
        (richardson, C.violet, "Richardson, order 4"),
    ):
        ax.loglog(h, np.maximum(np.abs(rule(c, 1.0, h) - dc(1.0)), 1e-15), ".", ms=4, color=color, label=label)
    ax.set(
        ylim=(1e-15, 30),
        xlabel="step h (hours)",
        ylabel="absolute error (mg/l per hour)",
        title="Higher order: a steeper descent and a better floor",
    )
    ax.legend(loc="lower left", markerscale=2.5)
    save(fig, __file__, "differentiation_error_comparison.svg")


def noisy_samples():
    dt = 0.1
    t = np.arange(0, 10 + dt / 2, dt)
    y = c(t) + np.random.default_rng(3).uniform(-0.05, 0.05, t.size)
    short = (y[2:] - y[:-2]) / (2 * dt)
    wide = (y[10:] - y[:-10]) / (10 * dt)
    fit = savgol_filter(y, 15, 3, deriv=1, delta=dt)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.7), sharey=True)
    for ax, x, d, title in (
        (axes[0], t[1:-1], short, "Central, h = 0.1"),
        (axes[1], t[5:-5], wide, "Central, h = 0.5"),
        (axes[2], t, fit, "Sliding cubic fit"),
    ):
        ax.plot(t, dc(t), color=C.blue, label="exact rate")
        ax.plot(x, d, ".", color=C.orange, ms=5, label="estimate")
        ax.set(title=title, xlabel="time t (hours)", xlim=(1.4, 10.1), ylim=(-2.2, 2.2))
    axes[0].set_ylabel("rate (mg/l per hour)")
    axes[0].legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "differentiation_noisy_samples.svg")


if __name__ == "__main__":
    three_secants()
    error_comparison()
    noisy_samples()
