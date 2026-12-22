"""Figures for lagrange_evaluation.md. Run: python plot_lagrange_evaluation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "9_cryptography")]
from lagrange_evaluation.implementation.lagrange_evaluation import lagrange_interpolate, reconstruct_secret
from numviz import C, save, use_style

use_style()

PRIME, SECRET = 97, 42
SHARES = [(x, (42 + 15 * x + 23 * x**2) % PRIME) for x in range(1, 6)]


def parabolas():
    """Ordinary arithmetic: y = 42 - 30 x + 8 x^2 through x = 1, 3, 5."""
    nodes = np.array([1.0, 3.0, 5.0])
    values = 42 - 30 * nodes + 8 * nodes**2
    x = np.linspace(-0.3, 5.6, 200)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for k, s in enumerate((0, 21, 63, 84)):
        y = lagrange_interpolate([0.0, 1.0, 3.0], [s, values[0], values[1]], x)
        axes[0].plot(x, np.where((y < 130) & (y > -20), y, np.nan), color=C.orange, lw=1.4, alpha=0.75, label="parabolas through both" if k == 0 else None)
        axes[0].plot(0, s, "o", color=C.red, label="possible secrets" if k == 0 else None)
    axes[0].plot(nodes[:2], values[:2], "o", color=C.ink, ms=9, label="two shares")
    axes[0].set_title("Two shares: any secret fits")
    axes[1].plot(x, lagrange_interpolate(nodes, values, x), color=C.orange, label="the only parabola")
    axes[1].plot(nodes, values, "o", color=C.ink, ms=9, label="three shares")
    axes[1].plot(0, 42, "o", color=C.red, ms=9, label="secret, 42")
    axes[1].set_title("Three shares: one parabola, one secret")
    for ax in axes:
        ax.axvline(0, color=C.gray, lw=1, ls="--")
        ax.set(xlabel="x", ylim=(-25, 200))
        ax.legend(loc="upper right")
    axes[0].set_ylabel("y")
    fig.tight_layout()
    save(fig, __file__, "lagrange_evaluation_parabolas.svg")


def field_polynomial():
    x = np.arange(PRIME)
    y = [lagrange_interpolate(*zip(*SHARES[:3]), int(i), modulus=PRIME) for i in x]
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    ax.plot(x, y, ".", color=C.blue, ms=7, label=r"$42+15x+23x^2$ mod 97")
    ax.plot(*zip(*SHARES), "o", color=C.orange, ms=9, mec="white", label="the five shares")
    ax.plot(0, SECRET, "o", color=C.red, ms=9, mec="white", label="the secret, at x = 0")
    ax.set(xlabel="x", ylabel="y", ylim=(-3, 113), title="Modulo 97 a parabola looks like scattered dots")
    ax.legend(loc="upper center", ncol=3, fontsize=9.5, columnspacing=1.0, handletextpad=0.3)
    save(fig, __file__, "lagrange_evaluation_field.svg")


def leak_counts():
    """Polynomials s + a1 x + a2 x^2 with f(1) = 80, counted for each secret s."""
    a1, a2 = np.meshgrid(np.arange(PRIME), np.arange(PRIME))
    with_modulus = [np.sum((s + a1 + a2) % PRIME == 80) for s in range(PRIME)]
    without = [np.sum(s + a1 + a2 == 80) for s in range(PRIME)]
    return with_modulus, without


def leak():
    with_modulus, without = leak_counts()
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
    for ax, counts, color, title in (
        (axes[0], without, C.red, "Ordinary integers: the share leaks"),
        (axes[1], with_modulus, C.blue, "Modulo 97: every secret equally likely"),
    ):
        ax.fill_between(range(PRIME), counts, step="mid", color=color, lw=0)
        ax.set(xlabel="candidate secret", title=title)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("polynomials with f(1) = 80")
    fig.tight_layout()
    save(fig, __file__, "lagrange_evaluation_leak.svg")


if __name__ == "__main__":
    parabolas()
    field_polynomial()
    leak()
