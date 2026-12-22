"""Figures for interpolation.md. Run: python plot_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style
from verify_examples import interpolants, runge, wavy

use_style()
STYLE = {
    "linear": (C.blue, "o"),
    "polynomial": (C.red, "s"),
    "spline": (C.orange, "^"),
    "gaussian": (C.violet, "D"),
}
NAMES = {"linear": "piecewise linear", "polynomial": "polynomial", "spline": "natural cubic spline", "gaussian": "Gaussian RBF"}


def four_answers():
    x, y = np.array([0.0, 1, 2]), np.array([1.0, 3, 2])
    q = np.linspace(0, 2, 400)
    fig, ax = plt.subplots()
    for name, s in interpolants(x, y).items():
        ax.plot(q, s(q), color=STYLE[name][0], label=NAMES[name])
    ax.axvline(1.5, ls=":", color=C.gray, lw=1.5)
    ax.plot(x, y, "o", color=C.ink, ms=9, zorder=5)
    ax.set(xlabel="x", ylabel="y", ylim=(0.8, 3.3), title="Same three points, four different answers")
    ax.legend(loc="lower center")
    save(fig, __file__, "interpolation_four_answers.svg")


def convergence():
    q = np.linspace(-1, 1, 4001)
    counts = np.arange(5, 42, 3)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for ax, f, title in ((axes[0], wavy, r"Very smooth: $e^x\sin 3x$"), (axes[1], runge, r"Harder: $1/(1+25x^2)$")):
        errors = {name: [] for name in STYLE}
        for n in counts:
            x = np.linspace(-1, 1, n)
            for name, s in interpolants(x, f(x)).items():
                errors[name].append(np.abs(s(q) - f(q)).max())
        for name, (color, mark) in STYLE.items():
            ax.semilogy(counts, errors[name], mark + "-", ms=5, lw=1.7, color=color, label=NAMES[name])
        ax.set(xlabel="number of equally spaced nodes", title=title, ylim=(1e-13, 1e6))
    axes[0].set_ylabel("largest error on [-1, 1]")
    axes[1].legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "interpolation_error_comparison.svg")


def one_bad_value():
    x, q = np.linspace(-1, 1, 11), np.linspace(-1, 1, 1001)
    bump = np.where(np.arange(11) == 5, 0.1, 0.0)
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
    for ax, (name, s) in zip(axes, interpolants(x, bump).items()):
        ax.plot(q, s(q), color=STYLE[name][0])
        ax.plot(x, bump, "o", color=C.ink, ms=4)
        ax.set(xlabel="x", title=NAMES[name], ylim=(-0.2, 0.7))
    axes[0].set_ylabel("change in the curve")
    fig.tight_layout()
    save(fig, __file__, "interpolation_one_bad_value.svg")


if __name__ == "__main__":
    four_answers()
    convergence()
    one_bad_value()
