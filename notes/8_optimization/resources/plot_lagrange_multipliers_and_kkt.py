"""Figures for lagrange_multipliers_and_kkt.md. Run: python plot_lagrange_multipliers_and_kkt.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "8_optimization")]
from numviz import C, save, use_style

use_style()


def tangency():
    r = np.sqrt(5)
    t = np.linspace(0, 2 * np.pi, 400)
    X, Y = np.meshgrid(np.linspace(-3.6, 3.6, 50), np.linspace(-3.6, 3.6, 50))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.8))
    ax = axes[0]
    ax.contour(X, Y, X + 2 * Y, levels=np.arange(-10, 11, 2.5), colors=C.light, linewidths=1.2, linestyles="solid")
    ax.plot(r * np.cos(t), r * np.sin(t), color=C.blue)
    for angle, color, name in ((np.arctan2(-2, -1), C.aqua, "minimum"), (np.arctan2(2, 1), C.red, "maximum"), (-0.35, C.orange, "neither")):
        p = r * np.array([np.cos(angle), np.sin(angle)])
        for vec, col, style in (((0.5, 1.0), C.ink, "-"), (0.28 * 2 * p / 2, C.blue, "-")):
            ax.annotate("", p + np.array(vec), xytext=p, arrowprops=dict(arrowstyle="->", color=col, lw=1.8))
        ax.plot(*p, "o", color=color, ms=9)
        ax.annotate(name, p, xytext={"minimum": (-62, -3), "maximum": (12, -5), "neither": (6, -18)}[name], textcoords="offset points", color=color)
    ax.set(xlabel="x", ylabel="y", aspect="equal", title="At an optimum the gradients line up", xlim=(-3.6, 3.6), ylim=(-3.6, 3.6))
    ax = axes[1]
    ax.plot(np.degrees(t), r * np.cos(t) + 2 * r * np.sin(t), color=C.blue)
    for angle, color, name in ((np.arctan2(-2, -1) + 2 * np.pi, C.aqua, "min, -5"), (np.arctan2(2, 1), C.red, "max, 5"), (2 * np.pi - 0.35, C.orange, "still sloping")):
        val = r * np.cos(angle) + 2 * r * np.sin(angle)
        ax.plot(np.degrees(angle), val, "o", color=color, ms=9)
        ax.annotate(name, (np.degrees(angle), val), xytext=(12, -3) if "max" in name else ((-20, 30) if "min" in name else (-92, 4)),
                    textcoords="offset points", color=color)
    ax.set(xlabel="angle along the circle (degrees)", ylabel="x + 2y", title="Walking along the constraint")
    fig.tight_layout()
    save(fig, __file__, "lagrange_tangency.svg")


def cases():
    X, Y = np.meshgrid(np.linspace(-0.3, 3.8, 200), np.linspace(-0.3, 3.2, 200))
    fig, ax = plt.subplots(figsize=(7.4, 5.4))
    ax.contour(X, Y, (X - 3) ** 2 + (Y - 2) ** 2, levels=np.array([0.5, 1, np.sqrt(2.5), 2.1, 2.7, 3.3]) ** 2, colors=C.light, linewidths=1)
    ax.fill([-0.3, 1.5, 1.5, -0.3], [-0.3, -0.3, 1.5, 3.3], color=C.blue, alpha=0.14, lw=0)
    ax.plot([-0.3, 3.3], [3.3, -0.3], color=C.blue)
    ax.plot([1.5, 1.5], [-0.3, 3.2], color=C.blue)
    ax.text(2.72, 0.4, "$x+y=3$", color=C.blue)
    ax.text(1.44, -0.12, "$x=1.5$", color=C.blue, ha="right")
    for p, name, off in (((3, 2), "A: none active", (-42, -22)), ((2, 1), "B: first only", (10, 0)), ((1.5, 2), "C: second only", (8, 8))):
        ax.plot(*p, "X", color=C.red, ms=10, mec="white")
        ax.annotate(name, p, xytext=off, textcoords="offset points", color=C.red)
    p = np.array([1.5, 1.5])
    for vec, name, off in (((0.55, 0.55), "", (0, 0)), ((1.1, 0), "", (0, 0))):
        ax.annotate("", p + np.array(vec) * 0.8, xytext=p, arrowprops=dict(arrowstyle="->", color=C.aqua, lw=2))
    ax.annotate("", p + 0.8 * np.array([1.65, 0.55]), xytext=p, arrowprops=dict(arrowstyle="->", color=C.orange, lw=2))
    ax.text(1.98, 1.78, r"$-\nabla f$", color=C.orange, va="center")
    ax.plot(*p, "*", color=C.ink, ms=16)
    ax.annotate("D: both, optimal", p, xytext=(-12, -4), textcoords="offset points", ha="right")
    ax.set(xlabel="x", ylabel="y", xlim=(-0.3, 3.8), ylim=(-0.3, 3.2), aspect="equal", title="Four guesses about which constraints matter")
    save(fig, __file__, "kkt_cases.svg")


def sensitivity():
    b = np.linspace(0, 4, 300)

    def value(b1):
        # minimize (x-3)^2+(y-2)^2 with x + y <= b1, x <= 1.5
        x = np.minimum(1.5, (b1 + 1) / 2)
        y = np.minimum(b1 - x, 2)
        return (x - 3) ** 2 + (y - 2) ** 2

    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    ax.plot(b, value(b), color=C.blue, label="optimal value $V(b_1)$")
    near = np.linspace(1.6, 4, 10)
    ax.plot(near, 2.5 - (near - 3), "--", color=C.orange, label=r"tangent of slope $-\lambda_1=-1$")
    ax.plot(3, 2.5, "o", color=C.orange, ms=9)
    ax.axvline(3.5, color=C.gray, ls=":", lw=1.4)
    ax.text(3.55, 6, "constraint\ninactive", color=C.gray)
    ax.set(xlabel="limit $b_1$ in $x+y\\leq b_1$", ylabel="best objective value", ylim=(0, 13), title="The multiplier is the price of the constraint")
    ax.legend(loc="upper center")
    save(fig, __file__, "kkt_sensitivity.svg")


if __name__ == "__main__":
    tangency()
    cases()
    sensitivity()
