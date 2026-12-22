"""Figures for runge_kutta.md. Run: python plot_runge_kutta.py"""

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
heun = import_module(f"{CHAPTER}.heun.implementation.heun").heun_method
rk4 = import_module(f"{CHAPTER}.runge_kutta.implementation.runge_kutta").runge_kutta_4

use_style()

METHODS = (("Euler", euler, 1, C.orange), ("Heun", heun, 2, C.aqua), ("RK4", rk4, 4, C.violet))


def f(t, u):
    return t * u


def exact(t):
    return np.exp(np.asarray(t) ** 2 / 2)


def stages():
    h, u = 1.0, 1.0
    k1 = f(0, u)
    k2 = f(h / 2, u + h / 2 * k1)
    k3 = f(h / 2, u + h / 2 * k2)
    k4 = f(h, u + h * k3)
    new = u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    points = [(0, u, k1), (h / 2, u + h / 2 * k1, k2), (h / 2, u + h / 2 * k2, k3), (h, u + h * k3, k4)]
    titles = ["k₁: slope at the start", "k₂: half a step along k₁", "k₃: half a step along k₂",
              "k₄: a full step along k₃"]
    fine = np.linspace(-0.12, 1.2, 200)
    fig, axes = plt.subplots(1, 5, figsize=(15, 3.9), sharey=True)
    for i, ax in enumerate(axes):
        ax.plot(fine, exact(fine), color=C.blue, label="exact")
        for j, (t, y, k) in enumerate(points[: i + 1]):
            now = j == i
            color = C.orange if now else C.gray
            ax.plot([t - 0.13, t + 0.13], [y - 0.13 * k, y + 0.13 * k], color=color, lw=3,
                    alpha=1 if now else 0.5)
            ax.plot(t, y, "o", color=color, ms=6, alpha=1 if now else 0.5)
        if 0 < i < 4:
            t, y, k = points[i]
            ax.plot([0, t], [u, y], "--", color=C.gray, lw=1.5)
        if i < 4:
            ax.set_title(titles[i], fontsize=11)
            ax.text(0.05, 0.88, f"slope {points[i][2]:g}", transform=ax.transAxes, color=C.orange, weight="bold")
        ax.set_xlabel("t")
    axes[4].plot([0, h], [u, new], "o-", color=C.violet, label="RK4 step")
    axes[4].set_title(f"weighted average: u = {new:.4f}", fontsize=11)
    axes[4].legend(loc="upper left")
    axes[0].set_ylabel("u")
    axes[0].set_ylim(0.88, 1.98)
    fig.tight_layout()
    save(fig, __file__, "rk4_stages.svg")


def cost():
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    for (name, method, stages_, color), slope in zip(METHODS, (1, 2, 4)):
        n = 2 ** np.arange(2, 16)
        n = n[n >= stages_]
        error = np.array([abs(method(f, 0, [1.0], 1, stages_ / m)[1][-1] - exact(1)) for m in n])
        ax.loglog(n, error, "o-", color=color, ms=5, label=f"{name} (slope −{slope})")
    ax.axhline(np.finfo(float).eps, ls="--", color=C.gray, lw=1.5)
    ax.text(5, 1.4e-16, "machine precision", color=C.gray, va="top")
    ax.set(xlabel="evaluations of f", ylabel="error at t = 1", ylim=(1e-17, 1),
           title="The same work, very different accuracy")
    ax.legend(loc="lower left", bbox_to_anchor=(0, 0.14))
    save(fig, __file__, "rk4_error_vs_cost.svg")


def stability():
    x, y = np.meshgrid(np.linspace(-3.6, 1.2, 500), np.linspace(-3.4, 3.4, 600))
    z = x + 1j * y
    regions = [("Euler", 1 + z, C.orange), ("Heun", 1 + z + z**2 / 2, C.aqua),
               ("RK4", 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24, C.violet)]
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.8), width_ratios=[1, 1.3])
    for name, amp, color in reversed(regions):
        left.contourf(x, y, np.abs(amp), levels=[0, 1], colors=[color], alpha=0.18)
        left.contour(x, y, np.abs(amp), levels=[1], colors=[color], linewidths=2)
    for name, at, color in (("Euler", (-1, 0.15), C.orange), ("Heun", (-1, 1.2), C.aqua),
                            ("RK4", (-1.15, 1.95), C.violet)):
        left.text(*at, name, color=color, ha="center", weight="bold")
    left.axhline(0, color=C.gray, lw=0.8)
    left.axvline(0, color=C.gray, lw=0.8)
    left.set(xlabel="Re hλ", ylabel="Im hλ", aspect="equal", title="Stable values of hλ")

    def stiff(t, u):
        return -50 * (u - np.cos(t))

    fine = np.linspace(0, 1.5, 600)
    a = 50 / 2501
    right.plot(fine, a * (50 * np.cos(fine) + np.sin(fine)) - 50 * a * np.exp(-50 * fine),
               color=C.blue, label="exact")
    for n, color in ((30, C.violet), (26, C.red)):
        t, u = rk4(stiff, 0, [0.0], 1.5, 1.5 / n)
        right.plot(t, u, "o-", ms=4, color=color, label=f"RK4, h = {1.5 / n:.4f}")
    right.set(xlabel="time t", ylabel="u", ylim=(-3, 1.3),
              title="u′ = −50(u − cos t): a slightly longer step is fatal")
    right.legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "rk4_stability.svg")


def energy():
    def oscillator(t, y):
        return np.array([y[1], -y[0]])

    periods = 200
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    for name, method, _, color in METHODS:
        t, y = method(oscillator, 0, [1.0, 0.0], 2 * np.pi * periods, 0.1)
        drift = np.abs((y**2).sum(axis=1) - 1)
        keep = np.unique(np.geomspace(1, len(t) - 1, 250).astype(int))
        ax.loglog(t[keep] / (2 * np.pi), drift[keep], color=color, label=name)
    ax.set(xlabel="periods", ylabel="relative energy error", ylim=(1e-9, 1e3),
           title="Harmonic oscillator, h = 0.1: every method drifts")
    ax.legend(loc="upper left")
    save(fig, __file__, "rk4_energy_drift.svg")


if __name__ == "__main__":
    stages()
    cost()
    stability()
    energy()
