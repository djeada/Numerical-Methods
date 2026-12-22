"""Figures for lagrange_polynomial_interpolation.md. Run: python plot_lagrange_polynomial_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style
from verify_examples import barycentric, chebyshev, runge

use_style()


def equal(n):
    return np.linspace(-1, 1, n + 1)


def basis():
    nodes, values = np.array([0.0, 1.0, 2.0]), np.array([1.0, 3.0, 2.0])
    x = np.linspace(-0.25, 2.25, 300)
    L = [barycentric(nodes, row)(x) for row in np.eye(3)]
    colors = (C.violet, C.aqua, C.yellow)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    for j, color in enumerate(colors):
        axes[0].plot(x, L[j], color=color, label=f"$L_{j}$")
        axes[0].plot(nodes[j], 1, "o", color=color, mec="white")
        axes[1].plot(x, values[j] * L[j], color=color, lw=1.5, label=f"${values[j]:.0f}\\,L_{j}$")
    axes[0].plot(nodes, 0 * nodes, "o", color=C.ink, ms=5)
    axes[0].set(title="Each basis polynomial owns one node", xlabel="x", ylabel=r"$L_j(x)$", ylim=(-0.5, 1.75))
    axes[1].plot(x, np.dot(values, L), color=C.orange, lw=2.8, label="sum $p$")
    axes[1].plot(nodes, values, "o", color=C.ink, label="data", zorder=5)
    axes[1].set(title="Scale by the data and add", xlabel="x", ylabel="y", ylim=(-1.3, 5.6))
    axes[0].legend(ncol=3, loc="upper center")
    axes[1].legend(ncol=3, loc="upper center")
    fig.tight_layout()
    save(fig, __file__, "lagrange_basis_and_sum.svg")


def runge_phenomenon():
    x = np.linspace(-1, 1, 1201)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, make, name in zip(axes, (equal, chebyshev), ("Equal spacing", "Chebyshev nodes")):
        nodes = make(10)
        p = barycentric(nodes, runge(nodes))(x)
        ax.plot(x, runge(x), color=C.blue, label="$1/(1+25x^2)$")
        ax.plot(x, p, color=C.orange, label="degree 10 interpolant")
        ax.plot(nodes, runge(nodes), "o", color=C.ink, ms=5)
        ax.set(xlabel="x", ylim=(-0.5, 2.1), title=f"{name}: largest error {np.abs(p - runge(x)).max():.2f}")
    axes[0].set_ylabel("y")
    axes[0].legend(loc="upper center")
    fig.tight_layout()
    save(fig, __file__, "lagrange_runge_phenomenon.svg")


def node_polynomial():
    x = np.linspace(-1, 1, 4001)
    degrees = np.arange(2, 41, 2)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    for make, color, name in ((equal, C.red, "equal spacing"), (chebyshev, C.aqua, "Chebyshev")):
        omega = np.prod(x[:, None] - make(10), axis=1)
        axes[0].plot(x, 1000 * omega, color=color, label=name)
        error = [np.abs(barycentric(make(n), runge(make(n)))(x) - runge(x)).max() for n in degrees]
        axes[1].semilogy(degrees, error, "o-", ms=5, color=color, label=name)
    axes[0].set(xlabel="x", ylabel=r"$1000\,\omega(x)$", ylim=(-10, 13), title="Node polynomial, 11 nodes")
    axes[1].set(xlabel="degree n", ylabel="largest error", title="Runge's function: growth or decay")
    axes[0].legend(loc="upper center", ncol=2)
    axes[1].legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "lagrange_node_placement.svg")


if __name__ == "__main__":
    basis()
    runge_phenomenon()
    node_polynomial()
