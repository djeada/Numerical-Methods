"""Figures for ordinary_differential_equations.md. Run: python plot_ordinary_differential_equations.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import C, save, use_style

CHAPTER = "7_ordinary_differential_equations"
euler = import_module(f"{CHAPTER}.euler.implementation.euler").euler_method
heun = import_module(f"{CHAPTER}.heun.implementation.heun").heun_method
rk4 = import_module(f"{CHAPTER}.runge_kutta.implementation.runge_kutta").runge_kutta_4

use_style()

METHODS = (("Euler", euler, 1, C.orange), ("Heun", heun, 2, C.aqua), ("RK4", rk4, 4, C.violet))


def spring(t, y):
    return np.array([y[1], -y[0] - 0.2 * y[1]])


def exact(t):
    w = np.sqrt(0.99)
    return np.exp(-0.1 * t) * (np.cos(w * t) + 0.1 / w * np.sin(w * t))


def slope_field():
    ts, us = np.linspace(0, 8, 23), np.linspace(-0.1, 1.6, 16)
    T, U = np.meshgrid(ts, us)
    slope = U * (1 - U)
    norm = np.hypot(1 / 8, slope / 1.7)
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.quiver(T, U, 1 / norm, slope / norm, angles="xy", scale_units="xy", scale=24, pivot="mid",
              color="#c6c6c6", headwidth=0, headlength=0, headaxislength=0, width=0.003)
    t = np.linspace(0, 8, 300)
    for u0 in (0.02, 0.1, 0.4, 1.5):
        ax.plot(t, u0 / (u0 + (1 - u0) * np.exp(-t)), color=C.blue)
        ax.plot(0, u0, "o", color=C.blue)
    for level, text in ((1, "u = 1 attracts"), (0, "u = 0 repels")):
        ax.axhline(level, color=C.gray, ls="--", lw=1.5)
        ax.text(8.15, level, text, color=C.gray, va="center")
    ax.set(xlabel="time t", ylabel="population u", xlim=(-0.2, 8.05), ylim=(-0.15, 1.65),
           title="One equation, many solutions: the start selects one")
    save(fig, __file__, "ode_slope_field.svg")


def comparison():
    fig, (left, right) = plt.subplots(1, 2, figsize=(12, 4.6), width_ratios=[1.25, 1])
    s = np.linspace(0, 20, 500)
    left.plot(s, exact(s), color=C.blue, lw=3, label="exact")
    for name, method, stages, color in METHODS:
        t, y = method(spring, 0, [1.0, 0.0], 20, 20 * stages / 100)
        left.plot(t, y[:, 0], "o-", ms=3.5, lw=1.4, color=color, label=name)
        n = 100 * 2 ** np.arange(0, 9)
        error = [np.max(np.abs(y[:, 0] - exact(t)))
                 for t, y in (method(spring, 0, [1.0, 0.0], 20, 20 * stages / m) for m in n)]
        right.loglog(n, error, "o-", ms=5, color=color, label=name)
    left.set(xlabel="time t", ylabel="position x", title="100 evaluations of f each", ylim=(-1.6, 1.9))
    left.legend(ncols=4, loc="upper center", columnspacing=1)
    right.set(xlabel="evaluations of f", ylabel="largest error on [0, 20]",
              title="More work, very different rewards")
    right.legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "ode_method_comparison.svg")


def adaptive():
    def van_der_pol(t, y):
        return [y[1], 5 * (1 - y[0] ** 2) * y[1] - y[0]]

    s = solve_ivp(van_der_pol, (0, 25), [2, 0], rtol=1e-5, atol=1e-7)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(8, 5.2), sharex=True, height_ratios=[1.3, 1])
    top.plot(s.t, s.y[0], "o-", ms=3.5, lw=1.4, color=C.orange)
    top.set(ylabel="x", title="An adaptive solver spends its steps on the jumps")
    bottom.semilogy(s.t[:-1], np.diff(s.t), color=C.violet)
    bottom.set(xlabel="time t", ylabel="step size")
    fig.align_ylabels()
    fig.tight_layout()
    save(fig, __file__, "ode_adaptive_steps.svg")
    return s


if __name__ == "__main__":
    slope_field()
    comparison()
    adaptive()
