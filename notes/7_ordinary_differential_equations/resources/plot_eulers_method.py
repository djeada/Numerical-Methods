"""Figures for eulers_method.md. Run: python plot_eulers_method.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import C, save, use_style

CHAPTER = "7_ordinary_differential_equations"
euler = import_module(f"{CHAPTER}.euler.implementation.euler").euler_method

use_style()

ROOM, START, K = 20.0, 90.0, 0.1


def cooling(t, u):
    return -K * (u - ROOM)


def exact(t, t0=0.0, u0=START):
    return ROOM + (u0 - ROOM) * np.exp(-K * (np.asarray(t) - t0))


def slope_field(ax, f, ts, us):
    """Short segments of slope f(t, u), all the same length on the screen."""
    T, U = np.meshgrid(ts, us)
    slope = f(T, U)
    sx, sy = np.ptp(ts), np.ptp(us)
    norm = np.hypot(1 / sx, slope / sy)
    ax.quiver(T, U, 1 / norm, slope / norm, angles="xy", color="#c6c6c6", pivot="mid",
              headwidth=0, headlength=0, headaxislength=0, width=0.004, scale_units="xy",
              scale=22)


def steps():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    fine = np.linspace(0, 20, 300)
    for ax, h in zip(axes, (5.0, 2.0)):
        slope_field(ax, cooling, np.linspace(0, 20, 17), np.linspace(15, 95, 15))
        t, u = euler(cooling, 0.0, [START], 20.0, h)
        ax.plot(fine, exact(fine), color=C.blue, label="exact")
        ax.plot(t, u, "o-", color=C.orange, label="Euler")
        ax.set(title=f"h = {h:g} min: {u[-1]:.1f}° at t = 20 (exact {exact(20):.1f}°)",
               xlabel="time t (min)", xticks=range(0, 21, 5))
    axes[0].set_ylabel("temperature u (°C)")
    axes[0].legend(frameon=True, facecolor="white", edgecolor="none", framealpha=1)
    fig.tight_layout()
    save(fig, __file__, "euler_steps_on_slope_field.svg")


def error_accumulation():
    h = 5.0
    t, u = euler(cooling, 0.0, [START], 15.0, h)
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    fine = np.linspace(0, 16, 300)
    ax.plot(fine, exact(fine), color=C.blue, label="exact solution")
    for i in (1, 2):
        s = np.linspace(t[i], 16, 100)
        ax.plot(s, exact(s, t[i], u[i]), "--", color=C.gray, lw=1.5,
                label="solution through each Euler point" if i == 1 else None)
    ax.plot(t, u, "o-", color=C.orange, label="Euler, h = 5")
    for i in range(3):
        top = exact(t[i + 1], t[i], u[i])
        ax.plot([t[i + 1]] * 2, [u[i + 1], top], color=C.red, lw=4, alpha=0.8,
                solid_capstyle="butt", label="local error of the step" if i == 0 else None)
    ax.set(xlabel="time t (min)", ylabel="temperature u (°C)", ylim=(20, 95),
           title="Each step drops onto a neighbouring solution curve")
    ax.legend()
    save(fig, __file__, "euler_error_accumulation.svg")


def stability():
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.7))
    fine = np.linspace(0, 100, 400)
    titles = {5: "h = 5: factor 0.5", 15: "h = 15: factor −0.5",
              20: "h = 20: factor −1", 25: "h = 25: factor −1.5"}
    for ax, (h, title) in zip(axes, titles.items()):
        t, u = euler(cooling, 0.0, [START], 100.0, h)
        ax.plot(fine, exact(fine), color=C.blue, label="exact")
        ax.plot(t, u, "o-", color=C.red if h > 20 else C.orange, ms=5, label="Euler")
        ax.set(title=title, xlabel="time t (min)")
        if h <= 20:
            ax.set_ylim(-60, 100)
    axes[0].set_ylabel("temperature u (°C)")
    axes[0].legend(loc="lower right")
    fig.tight_layout()
    save(fig, __file__, "euler_stability.svg")


def oscillator():
    def f(t, y):
        return np.array([y[1], -y[0]])

    t, y = euler(f, 0.0, [1.0, 0.0], 6 * np.pi, 0.1)
    s = np.linspace(0, 2 * np.pi, 300)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6), width_ratios=[1, 1.35])
    left.plot(np.cos(s), -np.sin(s), color=C.blue, label="exact orbit")
    left.plot(y[:, 0], y[:, 1], color=C.orange, label="Euler, h = 0.1")
    left.plot(1, 0, "o", color=C.ink)
    left.set(xlabel="position x", ylabel="velocity v", aspect="equal",
             title="The closed orbit becomes a spiral")
    right.plot(t, np.ones_like(t) * 0.5, color=C.blue, label="exact energy")
    right.plot(t, 0.5 * (y**2).sum(axis=1), color=C.orange, label="Euler, h = 0.1")
    right.set(xlabel="time t", ylabel="energy ½(x² + v²)", title="Energy appears from nowhere",
              ylim=(0, None))
    right.legend()
    fig.tight_layout()
    save(fig, __file__, "euler_oscillator_energy.svg")


if __name__ == "__main__":
    steps()
    error_accumulation()
    stability()
    oscillator()
