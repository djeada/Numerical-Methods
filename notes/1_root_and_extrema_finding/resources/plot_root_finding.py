"""Figures for root_finding.md. Run: python plot_root_finding.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


ROOT = 0.7390851332151607


def f(x):
    return x - np.cos(x)


def df(x):
    return 1 + np.sin(x)


def bisection(steps):
    a, b, out = 0.0, 1.0, []
    for _ in range(steps):
        c = (a + b) / 2
        out.append(c)
        if f(a) * f(c) < 0:
            b = c
        else:
            a = c
    return out


def newton(steps):
    out = [0.0]
    for _ in range(steps):
        out.append(out[-1] - f(out[-1]) / df(out[-1]))
    return out


def secant(steps):
    out = [0.0, 1.0]
    for _ in range(steps):
        p, q = out[-2:]
        out.append(q - f(q) * (q - p) / (f(q) - f(p)))
    return out


def fixed_point(steps):
    out = [0.0]
    for _ in range(steps):
        out.append(np.cos(out[-1]))
    return out


def ideas():
    x = np.linspace(-0.1, 1.15, 200)
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.9))
    for ax in axes[:3]:
        ax.plot(x, f(x), color=C.blue)
        ax.axhline(0, color=C.gray, lw=1)
        ax.set(ylim=(-1.2, 0.8))
    ax = axes[0]
    ax.plot([0, 1], [f(0), f(1)], "o", color=C.ink, ms=5)
    ax.plot([0, 1], [0, 0], color=C.orange, lw=6, alpha=0.35)
    ax.plot(0.5, 0, "o", color=C.orange)
    ax.set_title("Bisection\nhalve the bracket")
    ax = axes[1]
    x1 = newton(1)[1]
    ax.plot([0, x1], [f(0), 0], color=C.orange)
    ax.plot(0, f(0), "o", color=C.ink, ms=5)
    ax.plot(x1, 0, "o", color=C.orange)
    ax.set_title("Newton\nfollow the tangent")
    ax = axes[2]
    ax.plot([0, 1], [f(0), f(1)], color=C.orange)
    ax.plot([0, 1], [f(0), f(1)], "o", color=C.ink, ms=5)
    ax.plot(secant(1)[2], 0, "o", color=C.orange)
    ax.set_title("Secant\nfollow the chord")
    ax = axes[3]
    ax.plot(x, np.cos(x), color=C.blue)
    ax.plot(x, x, "--", color=C.gray, lw=1.4)
    p = fixed_point(9)
    px = np.repeat(p, 2)[:-1]
    py = np.r_[0.0, np.repeat(p[1:], 2)]
    ax.plot(px, py, color=C.orange, lw=1.4)
    ax.plot(0, 0, "o", color=C.ink, ms=5)
    ax.text(0.03, 1.05, "cos x", color=C.blue)
    ax.text(0.2, 0.08, "y = x", color=C.gray)
    ax.set_title("Relaxation\nbounce to a crossing")
    ax.set_ylim(-0.1, 1.2)
    for ax in axes:
        ax.set_xlabel("x")
    axes[0].set_ylabel(r"$f(x)=x-\cos x$")
    fig.tight_layout()
    save(fig, __file__, "root_finding_ideas.svg")


def race():
    def error(values):
        return np.abs(np.array(values) - ROOT)

    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    ax.semilogy(np.arange(1, 25), error(fixed_point(24))[1:], "o-", ms=4, lw=1.4, color=C.gray,
                label="relaxation, plain")
    # The two endpoint values come before the first midpoint.
    ax.semilogy(np.arange(3, 25), error(bisection(22)), "o-", ms=4, lw=1.4, color=C.blue,
                label="bisection")
    ax.semilogy(np.arange(2, 7), error(secant(5))[2:], "o-", color=C.orange, label="secant")
    ax.semilogy(2 * np.arange(1, 5), error(newton(4))[1:], "o-", color=C.aqua,
                label=r"Newton ($f$ and $f'$)")
    ax.set(xlabel="function and derivative evaluations", ylabel=r"error $|x-r|$",
           ylim=(1e-14, 2), title="Same equation, very different prices per digit")
    ax.legend(loc="lower right")
    save(fig, __file__, "root_finding_race.svg")


if __name__ == "__main__":
    ideas()
    race()
