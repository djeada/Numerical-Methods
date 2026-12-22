"""Figures for elliptic_curves.md. Run: python plot_elliptic_curves.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "9_cryptography")]
from elliptic_curves.implementation.elliptic_curves import is_on_curve, point_add, scalar_multiply
from numviz import C, save, use_style

use_style()

A, B, PRIME, G = -7, 10, 31, (1, 2)


def curve_branches(ax, lo=-3.5, hi=5.2):
    x = np.linspace(lo, hi, 4000)
    rhs = x**3 + A * x + B
    y = np.sqrt(np.where(rhs >= 0, rhs, np.nan))
    ax.plot(x, y, color=C.blue, label=r"$y^2=x^3-7x+10$")
    ax.plot(x, -y, color=C.blue)
    ax.axhline(0, color=C.light, lw=1)


def dot(ax, x, y, name, color, shift):
    ax.plot(x, y, "o", color=color, mec="white", ms=9, zorder=5)
    ax.annotate(name, (x, y), xytext=shift, textcoords="offset points", color=C.ink)


def chord_and_tangent():
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), sharey=True)
    x = np.array([-4.2, 4.6])
    ax = axes[0]
    curve_branches(ax, hi=3.8)
    ax.plot(x, x + 1, color=C.orange, lw=1.6, label="line through P and Q")
    ax.plot([-3, -3], [-2, 2], "--", color=C.gray, lw=1.6, label="reflection")
    dot(ax, 1, 2, "P = (1, 2)", C.ink, (6, -19))
    dot(ax, 3, 4, "Q = (3, 4)", C.ink, (-68, 5))
    dot(ax, -3, -2, "third point (-3, -2)", C.gray, (9, -13))
    dot(ax, -3, 2, "P + Q = (-3, 2)", C.orange, (9, -3))
    ax.set(title="Adding two points", xlabel="x", ylabel="y", ylim=(-6, 10), xlim=(-4.2, 4.6))
    ax.legend(loc="upper right", fontsize=9)
    ax = axes[1]
    curve_branches(ax, hi=3.8)
    ax.plot(x, 3 - x, color=C.orange, lw=1.6, label="tangent at P")
    ax.plot([-1, -1], [-4, 4], "--", color=C.gray, lw=1.6, label="reflection")
    dot(ax, 1, 2, "P = (1, 2)", C.ink, (-58, -16))
    dot(ax, -1, 4, "third point (-1, 4)", C.gray, (9, 5))
    dot(ax, -1, -4, "2P = (-1, -4)", C.orange, (10, -10))
    ax.set(title="Doubling one point", xlabel="x", xlim=(-4.2, 4.6))
    ax.legend(loc="upper right", fontsize=9)
    fig.tight_layout()
    save(fig, __file__, "elliptic_curves_chord_tangent.svg")


def finite_field():
    points = [(x, y) for x in range(PRIME) for y in range(PRIME) if is_on_curve((x, y), A, B, PRIME)]
    P, Q = (1, 2), (3, 4)
    R = point_add(P, Q, A, PRIME, b=B)
    fig, ax = plt.subplots(figsize=(6.4, 6))
    line = [(x, (x + 1) % PRIME) for x in range(PRIME)]
    ax.plot(*zip(*line), "s", ms=4, color=C.light, label=r"line $y=x+1$ mod 31")
    ax.plot(*zip(*points), "o", ms=6, color=C.blue, label="points of the curve")
    ax.axhline(PRIME / 2, ls="--", color=C.gray, lw=1.2)
    third = (R[0], -R[1] % PRIME)
    ax.annotate("", (R[0], R[1] + 0.6), xytext=(third[0], third[1] - 0.6), arrowprops=dict(arrowstyle="->", color=C.gray))
    for point, name, color, shift in (
        (P, "P", C.ink, (-13, -4)),
        (Q, "Q", C.ink, (7, -3)),
        (third, "third point", C.gray, (-68, -4)),
        (R, "P + Q", C.orange, (8, -4)),
    ):
        dot(ax, *point, name, color, shift)
    ax.set(xlabel="x", ylabel="y", xlim=(-1, 31), ylim=(-1, 34.5), title="The same curve and the same sum, modulo 31")
    ax.set_aspect("equal")
    ax.legend(loc="upper center", ncol=2, fontsize=9)
    save(fig, __file__, "elliptic_curves_finite_field.svg")


def scrambled_multiples():
    k = np.arange(1, 37)
    x = [scalar_multiply(int(i), G, A, PRIME, b=B)[0] for i in k]
    fig, ax = plt.subplots(figsize=(7.6, 4.2))
    ax.plot(k, x, "o-", color=C.orange, lw=0.8, ms=6)
    ax.axvline(18.5, ls="--", color=C.gray, lw=1.2)
    ax.annotate("mirror: 37 - k has the same x", (18.5, 32.3), xytext=(6, 0), textcoords="offset points", color=C.gray, fontsize=10)
    ax.set(xlabel="k", ylabel="x-coordinate of kG", ylim=(-1.5, 34), title="Neighbouring k land far apart")
    save(fig, __file__, "elliptic_curves_multiples.svg")


if __name__ == "__main__":
    chord_and_tangent()
    finite_field()
    scrambled_multiples()
