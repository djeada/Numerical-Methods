"""Figures for simulated_annealing.md. Run: python plot_simulated_annealing.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from global_optimization.implementation.global_optimization import simulated_annealing
from numviz import C, save, use_style

use_style()

BOUNDS = [(-5.0, 5.0)]


def wavy(x):
    u = x[0] - 1.7
    return 0.25 * u * u + 1.5 * (1 - np.cos(2 * np.pi * u))


def chain(temperature, sigma, steps, x0, seed):
    """Every state of an annealing run; the schedule is a function of the step."""
    rng = np.random.default_rng(seed)
    x, fx, xs = x0, wavy([x0]), [x0]
    for k in range(steps):
        y = np.clip(x + sigma * rng.standard_normal(), *BOUNDS[0])
        fy = wavy([y])
        if fy <= fx or rng.random() < np.exp(-(fy - fx) / temperature(k)):
            x, fx = y, fy
        xs.append(x)
    return np.array(xs)


def boltzmann():
    grid = np.linspace(-5, 5, 1001)
    f = np.array([wavy([v]) for v in grid])
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.9))
    for ax, T in zip(axes, (10, 2, 0.4)):
        x = rng.uniform(-5, 5, 4000)
        samples = []
        for k in range(1500):  # many independent chains at a fixed temperature
            y = x + rng.normal(0, 1.0, x.size)
            fy = 0.25 * (y - 1.7) ** 2 + 1.5 * (1 - np.cos(2 * np.pi * (y - 1.7)))
            fx = 0.25 * (x - 1.7) ** 2 + 1.5 * (1 - np.cos(2 * np.pi * (x - 1.7)))
            ok = (np.abs(y) <= 5) & (rng.random(x.size) < np.exp(np.minimum(0, (fx - fy) / T)))
            x = np.where(ok, y, x)
            if k >= 1000 and k % 50 == 0:
                samples.append(x)
        w = np.exp(-f / T)
        ax.hist(np.concatenate(samples), bins=100, range=(-5, 5), density=True, color=C.orange, alpha=0.55, label="visited points")
        ax.plot(grid, w / trapezoid(w, grid), color=C.ink, lw=1.4, label=r"$e^{-f/T}$, normalized")
        ax.set(xlabel="x", title=f"T = {T}")
    axes[0].set_ylabel("density")
    axes[0].set_ylim(0, 0.32)
    axes[0].legend(loc="upper left", fontsize=10)
    fig.tight_layout()
    save(fig, __file__, "annealing_boltzmann.svg")


def run():
    n, T0 = 2000, 10.0
    rate = (0.01 / T0) ** (1 / n)
    hot = chain(lambda k: T0 * rate**k, 0.2, n, -4.0, 3)
    cold = chain(lambda k: 1e-3, 0.2, n, -4.0, 3)
    grid = np.linspace(-5, 5, 500)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), width_ratios=(1, 1.7), sharey=True)
    axes[0].plot([wavy([v]) for v in grid], grid, color=C.blue)
    axes[0].plot(0, 1.7, "*", color=C.ink, ms=14)
    axes[0].plot(wavy([-4]), -4, "o", color=C.ink)
    axes[0].annotate("start", (wavy([-4]), -4), xytext=(6, 6), textcoords="offset points")
    axes[0].set(xlabel="f(x)", ylabel="x", title="The landscape, on its side")
    axes[1].plot(hot, color=C.orange, lw=0.8, label="annealed from T = 10 to 0.01")
    axes[1].plot(cold, color=C.red, lw=1.2, label="cold from the start")
    axes[1].axhline(1.7, color=C.gray, ls=":", lw=1.2)
    axes[1].set(xlabel="proposal number", title="Wandering first, settling later", ylim=(-5.2, 6.8))
    axes[1].legend(loc="upper left", ncols=2)
    fig.tight_layout()
    save(fig, __file__, "annealing_run.svg")


def success():
    temperatures = [0.03, 0.1, 0.3, 1, 3, 10, 30, 100]
    fig, ax = plt.subplots(figsize=(7.6, 4.5))
    for sigma, color in ((0.2, C.orange), (0.3, C.aqua), (0.5, C.violet)):
        rate = []
        for T0 in temperatures:
            cooling = (0.01 / T0) ** (1 / 2000)
            wins = [simulated_annealing(wavy, BOUNDS, np.array([-4.0]), T0, cooling, sigma, 2000, s)[1] < 0.1 for s in range(200)]
            rate.append(np.mean(wins))
        print(sigma, rate)
        ax.semilogx(temperatures, rate, "o-", color=color, label=rf"$\sigma={sigma}$")
    ax.set(xlabel="starting temperature $T_0$", ylabel="fraction of 200 runs that succeed", ylim=(-0.04, 1.06),
           title="Heat matters when the steps are too short to jump")
    ax.legend(loc="center left", bbox_to_anchor=(0.0, 0.42))
    save(fig, __file__, "annealing_success.svg")


if __name__ == "__main__":
    boltzmann()
    run()
    success()
