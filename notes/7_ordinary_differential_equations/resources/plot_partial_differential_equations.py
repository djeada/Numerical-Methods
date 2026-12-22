"""Figures for partial_differential_equations.md. Run: python plot_partial_differential_equations.py"""

import sys
from importlib import import_module
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src")]
from numviz import BLUES, C, save, use_style

pde = import_module(
    "7_ordinary_differential_equations.partial_differential_equations"
    ".implementation.partial_differential_equations"
)

use_style()


def ftcs(u, r, steps):
    """The bare FTCS loop. The repository function refuses r > 1/2; this one does not."""
    u = np.array(u, dtype=float)
    for _ in range(steps):
        u[1:-1] = u[1:-1] + r * (u[2:] - 2 * u[1:-1] + u[:-2])
    return u


def leapfrog(u, nu, steps):
    """The bare leapfrog loop for a string released from rest, without the CFL check."""
    old = np.array(u, dtype=float)
    lap = lambda w: w[2:] - 2 * w[1:-1] + w[:-2]
    new = old.copy()
    new[1:-1] += 0.5 * nu**2 * lap(old)
    for _ in range(steps - 1):
        nxt = np.zeros_like(new)
        nxt[1:-1] = 2 * new[1:-1] - old[1:-1] + nu**2 * lap(new)
        old, new = new, nxt
    return new


def heat():
    x = np.linspace(0, 1, 101)
    u0 = np.where((x > 0.25) & (x < 0.5), 100.0, 0.0) + np.where((x > 0.7) & (x < 0.8), 60.0, 0.0)
    dt = 0.4 * 0.01**2
    t, _, u = pde.heat_equation_explicit(u0, x, 0.1, dt, 1.0)
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.5), width_ratios=[1.15, 1])
    times = (0, 0.0004, 0.004, 0.02, 0.08)
    for k, time in enumerate(times):
        n = np.argmin(np.abs(t - time))
        left.plot(x, u[n], color=BLUES(0.3 + 0.17 * k), label=f"t = {time:g}")
    left.set(xlabel="position x", ylabel="temperature u", title="Sharp edges vanish first",
             ylim=(0, 128))
    left.legend(ncols=3, loc="upper center")
    keep = np.unique(np.geomspace(1, len(t) - 1, 200).astype(int))
    mesh = right.pcolormesh(x, t[keep], u[keep], cmap=BLUES, shading="gouraud", rasterized=True)
    right.set(xlabel="position x", ylabel="time t", yscale="log", title="The same run in space and time")
    right.grid(False)
    fig.colorbar(mesh, ax=right, label="temperature u")
    fig.tight_layout()
    save(fig, __file__, "pde_heat_diffusion.svg")


def instability():
    x = np.linspace(0, 1, 41)
    u0 = np.where(np.abs(x - 0.5) < 0.13, 100.0, 0.0)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.1))
    for ax, (r, steps) in zip(axes, ((0.48, 100), (0.52, 40), (0.52, 100))):
        u = ftcs(u0, r, steps)
        if r < 0.5:
            ax.plot(x, u0, color=C.gray, lw=1.3, label="start")
        ax.plot(x, u, "o-", ms=4, color=C.orange if r < 0.5 else C.red, label="FTCS")
        ax.set(xlabel="position x", title=f"r = {r}, after {steps} steps")
    axes[0].set_ylabel("temperature u")
    axes[0].legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "pde_ftcs_instability.svg")


def amplification():
    theta = np.linspace(0, np.pi, 300)
    s = 4 * np.sin(theta / 2) ** 2
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    ax.axhspan(-1, 1, color=C.gray, alpha=0.08, lw=0)
    ax.plot(theta, np.exp(-0.5 * theta**2), color=C.blue, label="exact decay, r = 0.5")
    ax.plot(theta, 1 - 0.5 * s, color=C.orange, label="explicit, r = 0.5")
    ax.plot(theta, 1 - 0.6 * s, color=C.red, label="explicit, r = 0.6")
    ax.plot(theta, 1 / (1 + 0.5 * s), color=C.aqua, label="implicit, r = 0.5")
    ax.text(np.pi, 1.03, "stable between −1 and 1", color=C.gray, ha="right")
    ax.set(xlabel="phase change per grid cell, θ = kΔx", ylabel="amplification factor G",
           title="The shortest waves decide stability",
           xticks=[0, np.pi / 2, np.pi], xticklabels=["0 (long waves)", "π/2", "π (zigzag)"])
    ax.legend(loc="lower left")
    save(fig, __file__, "pde_amplification_factor.svg")


def wave():
    x = np.linspace(0, 1, 101)
    u0 = np.exp(-(((x - 0.5) / 0.02) ** 2))
    u0[[0, -1]] = 0
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
    for ax, (nu, steps) in zip(axes, ((1.0, 30), (0.5, 60), (1.05, 18))):
        u = leapfrog(u0, nu, steps)
        true = 0.5 * sum(np.exp(-(((x - 0.5 + s * nu * steps * 0.01) / 0.02) ** 2)) for s in (1, -1))
        ax.plot(x, u0, color="#b0b0b0", lw=1.3, label="start")
        ax.plot(x, true, color=C.blue, label="exact")
        ax.plot(x, u, "o-", ms=3, lw=1.3, color=C.red if nu > 1 else C.orange, label="leapfrog")
        ax.set(xlabel="position x", title=f"ν = {nu:g}, after {steps} steps", ylim=(-0.75, 1.1))
    axes[0].set_ylabel("displacement u")
    axes[0].legend(loc="lower center", ncols=3, columnspacing=1, handlelength=1.3)
    fig.tight_layout()
    save(fig, __file__, "pde_wave_cfl.svg")


if __name__ == "__main__":
    heat()
    instability()
    amplification()
    wave()
