"""Figures for gaussian_interpolation.md. Run: python plot_gaussian_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style
from verify_examples import bells_unchecked, gauss_matrix, leave_one_out, repo, runge, wavy

GaussianRBFInterpolator = repo("gaussian_interpolation", "gaussian_rbf").GaussianRBFInterpolator
use_style()


def sum_of_bells():
    x, y = np.array([0.0, 1, 2]), np.array([0.0, 0.5, 0])
    q = np.linspace(-2, 4, 400)
    s = GaussianRBFInterpolator(x, y, 1.0)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for j, color in enumerate((C.violet, C.aqua, C.yellow)):
        bell = np.exp(-((q - x[j]) ** 2))
        axes[0].plot(q, bell, color=color, label=f"centre {x[j]:.0f}")
        axes[1].plot(q, s.weights[j] * bell, color=color, lw=1.5, label=f"weight {s.weights[j]:.3f}")
    axes[0].plot(x, 0 * x, "o", color=C.ink, ms=6)
    axes[0].set(title="One bell per data site", xlabel="x", ylabel="kernel", ylim=(-0.06, 1.4))
    axes[1].plot(q, s(q), color=C.orange, lw=2.8, label="sum s(x)")
    axes[1].plot(x, y, "o", color=C.ink, ms=6, zorder=5)
    axes[1].set(title="Weighted bells add up to the data", xlabel="x", ylabel="y", ylim=(-0.35, 1.15))
    axes[0].legend(loc="upper center", ncol=3)
    axes[1].legend(loc="upper center", ncol=2)
    fig.tight_layout()
    save(fig, __file__, "gaussian_rbf_sum_of_bells.svg")


def three_widths():
    nodes, x = np.linspace(-1, 1, 11), np.linspace(-1, 1, 1201)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, eps, name in zip(axes, (1, 5, 30), ("too flat", "good", "too narrow")):
        s = GaussianRBFInterpolator(nodes, runge(nodes), eps)(x)
        ax.plot(x, runge(x), color=C.blue, label="true function")
        ax.plot(x, s, color=C.orange, lw=1.7, label="interpolant")
        ax.plot(nodes, runge(nodes), "o", color=C.ink, ms=5)
        ax.set(xlabel="x", ylim=(-0.4, 1.35), title=f"Shape {eps}: {name}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="upper left", fontsize=9.5, ncol=2)
    fig.tight_layout()
    save(fig, __file__, "gaussian_rbf_three_widths.svg")


def trade_off():
    nodes, x = np.linspace(-1, 1, 15), np.linspace(-1, 1, 2001)
    shapes = np.geomspace(0.35, 20, 60)
    error, loo, cond = [], [], []
    for eps in shapes:
        s = bells_unchecked(nodes, wavy(nodes), eps)  # the class refuses the left end
        error.append(np.abs(s(x) - wavy(x)).max())
        loo.append(np.sqrt(np.mean(leave_one_out(nodes, wavy(nodes), eps) ** 2)))
        cond.append(np.linalg.cond(gauss_matrix(nodes, eps)))
    fig, axes = plt.subplots(2, 1, figsize=(7.4, 6.6), sharex=True)
    axes[0].loglog(shapes, error, color=C.red, label="largest true error")
    axes[0].loglog(shapes, loo, "--", color=C.violet, label="leave-one-out estimate")
    axes[0].set(ylabel="error", title="Accuracy improves as the bells widen, then breaks down")
    axes[0].legend(loc="lower right")
    axes[1].loglog(shapes, cond, color=C.orange)
    axes[1].axhline(1 / np.finfo(float).eps, ls="--", color=C.gray, lw=1.5)
    axes[1].text(2.3, 1.2e16, "limit of double precision", color=C.gray)
    axes[1].set(xlabel=r"shape parameter $\varepsilon$", ylabel="condition number", title="The price: a nearly singular matrix")
    fig.tight_layout()
    save(fig, __file__, "gaussian_rbf_trade_off.svg")


if __name__ == "__main__":
    sum_of_bells()
    three_widths()
    trade_off()
