"""Figures for regression.md. Run: python plot_regression.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style
from verify_examples import bias_variance, noisy_sample, polynomial_errors, wave

use_style()


def three_models():
    x, y, *_ = noisy_sample()
    t = np.linspace(0, 1, 800)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
    for ax, degree, name in zip(axes, (1, 3, 12), ("too stiff", "about right", "too flexible")):
        ax.plot(t, wave(t), color=C.blue, label="true curve")
        ax.plot(t, np.polynomial.Polynomial.fit(x, y, degree)(t), color=C.orange, label="fitted polynomial")
        ax.plot(x, y, "o", color=C.ink, ms=5, label="data")
        ax.set(xlabel="x", ylim=(-1.9, 1.9), title=f"Degree {degree}: {name}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="lower left", fontsize=9.5)
    fig.tight_layout()
    save(fig, __file__, "regression_three_models.svg")


def error_curves():
    degrees = np.arange(0, 14)
    train, cv, new = np.array([polynomial_errors(d) for d in degrees]).T
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4))
    ax = axes[0]
    ax.semilogy(degrees, new, "o-", ms=5, color=C.red, label="1000 new points")
    ax.semilogy(degrees, cv, "s-", ms=5, color=C.violet, label="cross-validation")
    ax.semilogy(degrees, train, "o-", ms=5, color=C.gray, label="training data")
    ax.set(xlabel="polynomial degree", ylabel="root-mean-square error", title="Training error never warns you")
    ax.legend(loc="upper left")
    ax = axes[1]
    bias, variance = np.array([bias_variance(d) for d in degrees]).T
    ax.semilogy(degrees, bias + variance, "o-", ms=5, color=C.red, label="sum")
    ax.semilogy(degrees, bias, "--", color=C.blue, label="squared bias")
    ax.semilogy(degrees, variance, "--", color=C.orange, label="variance")
    ax.set(xlabel="polynomial degree", ylabel="mean squared deviation from truth", ylim=(1e-3, 1.5),
           title="Why: bias falls, variance climbs")
    ax.legend(loc="upper right")
    fig.tight_layout()
    save(fig, __file__, "regression_error_vs_degree.svg")


def residual_pattern():
    x = np.arange(11.0)
    y = x**2
    line = np.polynomial.Polynomial.fit(x, y, 1)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    axes[0].plot(x, line(x), color=C.orange, label="fitted line")
    axes[0].plot(x, y, "o", color=C.ink, label="data")
    axes[0].set(xlabel="x", ylabel="y", title="R² = 0.93 looks respectable")
    axes[0].legend(loc="upper left")
    axes[1].axhline(0, color=C.gray, lw=1.5)
    axes[1].vlines(x, 0, y - line(x), color=C.red, lw=1.5)
    axes[1].plot(x, y - line(x), "o", color=C.red)
    axes[1].set(xlabel="x", ylabel="residual", title="The residuals say the model is wrong")
    fig.tight_layout()
    save(fig, __file__, "regression_residual_pattern.svg")


if __name__ == "__main__":
    three_models()
    error_curves()
    residual_pattern()
