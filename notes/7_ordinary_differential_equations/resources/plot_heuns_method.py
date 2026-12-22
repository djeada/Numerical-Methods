"""Figures for heuns_method.md. Run: python plot_heuns_method.py"""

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

use_style()


def logistic(t, u):
    return u * (1 - u)


def exact(t):
    return 1 / (1 + 9 * np.exp(-np.asarray(t)))


def one_step():
    h, u0 = 1.0, 0.1
    k1 = logistic(0, u0)
    guess = u0 + h * k1
    k2 = logistic(h, guess)
    new = u0 + h * (k1 + k2) / 2
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.7))
    t = np.linspace(0, 1.25, 200)
    left.plot(t, exact(t), color=C.blue)
    left.annotate("exact", (1.15, exact(1.15)), xytext=(-14, 0), textcoords="offset points",
                  color=C.blue, ha="right")
    left.plot([0, h], [u0, guess], "--", color=C.gray)
    left.plot(h, guess, "o", color=C.gray)
    left.annotate("predicted end (Euler)", (h, guess), xytext=(12, -14),
                  textcoords="offset points", color=C.gray)
    left.plot([h - 0.16, h + 0.16], [guess - 0.16 * k2, guess + 0.16 * k2], color=C.violet, lw=3)
    left.annotate(f"slope there\nk₂ = {k2:.4f}", (h + 0.16, guess + 0.16 * k2), xytext=(6, -14),
                  textcoords="offset points", color=C.violet)
    left.plot([0, h], [u0, new], "-", color=C.orange)
    left.plot([0, h], [u0, new], "o", color=C.orange)
    left.annotate("corrected end (Heun)", (h, new), xytext=(-34, 2),
                  textcoords="offset points", color=C.orange, ha="right", va="center")
    left.annotate(f"slope k₁ = {k1:.2f}", (0.4, u0 + 0.4 * k1), xytext=(8, -14),
                  textcoords="offset points", color=C.gray)
    left.set(xlabel="time t", ylabel="population u", xlim=(-0.05, 1.65), ylim=(0.08, 0.275),
             title="Predict, look at the slope there, correct")

    s = np.linspace(0, h, 200)
    slope = logistic(s, exact(s))
    right.plot(s, slope, color=C.blue, label="true slope u′(t)")
    right.fill_between([0, h], [k1, k1], [k1, k2], color=C.orange, alpha=0.3, lw=0,
                       label="added by Heun")
    right.plot([0, h], [k1, k2], "o-", color=C.orange)
    right.fill_between([0, h], [k1, k1], color=C.gray, alpha=0.25, lw=0,
                       label="Euler's area")
    right.annotate("k₁", (0, k1), xytext=(-4, 8), textcoords="offset points", color=C.orange,
                   ha="right")
    right.annotate("k₂", (h, k2), xytext=(8, -4), textcoords="offset points", color=C.orange)
    right.set(xlabel="time t", ylabel="slope u′", ylim=(0, 0.21), xlim=(-0.08, 1.1),
              title="The change in u is an area")
    right.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "heun_one_step.svg")


def cost():
    evaluations = 2 ** np.arange(2, 13)
    e = [abs(euler(logistic, 0, [0.1], 2, 2 / n)[1][-1] - exact(2)) for n in evaluations]
    d = [abs(heun(logistic, 0, [0.1], 2, 4 / n)[1][-1] - exact(2)) for n in evaluations]
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(evaluations, e, "o-", color=C.orange, label="Euler")
    ax.loglog(evaluations, d, "o-", color=C.aqua, label="Heun")
    ax.loglog(evaluations, 4 * e[-1] * evaluations[-1] / evaluations, ":", color=C.gray, label="slope −1")
    ax.loglog(evaluations, 4 * d[-1] * (evaluations[-1] / evaluations) ** 2, "--", color=C.gray,
              label="slope −2")
    ax.set(xlabel="evaluations of f", ylabel="error at t = 2",
           title="For the same work, Heun is far ahead")
    ax.legend()
    save(fig, __file__, "heun_error_vs_cost.svg")


def stiff():
    def f(t, u):
        return -50 * (u - np.cos(t))

    fine = np.linspace(0, 1.512, 600)
    # exact solution of u' = -50(u - cos t), u(0) = 0
    a = 50 / (50**2 + 1)
    true = a * (50 * np.cos(fine) + np.sin(fine)) - a * 50 * np.exp(-50 * fine)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for ax, h in zip(axes, (0.036, 0.042)):
        t, u = heun(f, 0, [0.0], 1.512, h)
        ax.plot(fine, true, color=C.blue, label="exact")
        ax.plot(t, u, "o-", ms=4, color=C.orange if h < 0.04 else C.red, label="Heun")
        factor = 1 - 50 * h + (50 * h) ** 2 / 2
        ax.set(xlabel="time t", title=f"h = {h}: factor {factor:.3f} per step")
    axes[0].set_ylabel("u")
    axes[0].legend(loc="lower center")
    fig.tight_layout()
    save(fig, __file__, "heun_stiff.svg")


if __name__ == "__main__":
    one_step()
    cost()
    stiff()
