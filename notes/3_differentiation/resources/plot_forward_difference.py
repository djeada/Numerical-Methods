"""Figures for forward_difference.md. Run: python plot_forward_difference.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def secants():
    x0, f, slope = 1.0, np.sin, np.cos(1.0)
    x = np.linspace(0.3, 2.45, 300)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.8), sharey=True)
    for ax, h in zip(axes, (1.0, 0.5, 0.1)):
        q = (f(x0 + h) - f(x0)) / h
        ax.plot(x, f(x), color=C.blue, label=r"$\sin x$")
        ax.plot(x, f(x0) + slope * (x - x0), "--", color=C.gray, lw=1.5, label="tangent")
        ax.plot(x, f(x0) + q * (x - x0), color=C.orange, label="secant")
        ax.plot([x0, x0 + h], [f(x0), f(x0 + h)], "o", color=C.orange, mec="white")
        ax.set_title(f"h = {h}: slope {q:.4f}")
        ax.set_xlabel("x")
        ax.set_ylim(0.2, 1.6)
    axes[0].set_ylabel("f(x)")
    axes[0].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "forward_difference_secants.svg")


def error_v():
    h = np.logspace(-15, 0, 240)
    err = np.abs((np.sin(1 + h) - np.sin(1)) / h - np.cos(1))
    eps = np.finfo(float).eps
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(h, np.maximum(err, 1e-12), ".", color=C.orange, ms=5, label="measured error")
    ax.loglog(h, h / 2 * np.sin(1), "--", color=C.blue, label=r"truncation  $\frac{h}{2}|f''|$")
    ax.loglog(h, eps * np.sin(1) / h, "--", color=C.violet, label=r"roundoff  $\varepsilon |f|/h$")
    ax.set_ylim(1e-11, 3)
    ax.annotate("best step near $10^{-8}$", (1.5e-8, 9e-9), xytext=(2e-13, 4e-11),
                color=C.gray, arrowprops=dict(arrowstyle="->", color=C.gray))
    ax.set(xlabel="step h", ylabel="absolute error",
           title="Shrinking h helps, until roundoff takes over")
    ax.legend(loc="upper center")
    save(fig, __file__, "forward_difference_error_vs_step.svg")


if __name__ == "__main__":
    secants()
    error_v()
