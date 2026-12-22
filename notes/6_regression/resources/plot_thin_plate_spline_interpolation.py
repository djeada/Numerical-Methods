"""Figures for thin_plate_spline_interpolation.md. Run: python plot_thin_plate_spline_interpolation.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import BLUES, C, DIVERGING, save, use_style
from verify_examples import hills, scattered_sites, tps

use_style()
G = np.linspace(0, 1, 61)
X, Y = np.meshgrid(G, G)
Q = np.column_stack((X.ravel(), Y.ravel()))


def kernel_and_saddle():
    fig = plt.figure(figsize=(11, 4.4))
    ax = fig.add_subplot(1, 2, 1)
    r = np.linspace(1e-9, 1.5, 300)
    ax.plot(r, r**2 * np.log(r), color=C.orange)
    ax.plot([0, 1], [0, 0], "o", color=C.ink, ms=6)
    low = np.exp(-0.5)
    ax.plot(low, low**2 * np.log(low), "o", color=C.red)
    ax.annotate("lowest at $r=e^{-1/2}$", (low, -0.184), xytext=(0.62, 0.3), color=C.red,
                arrowprops=dict(arrowstyle="->", color=C.red))
    ax.set(xlabel="distance r", ylabel=r"$r^2\ln r$", title="The kernel is not a bell")
    ax = fig.add_subplot(1, 2, 2, projection="3d")
    g = np.linspace(0, 1, 25)
    gx, gy = np.meshgrid(g, g)
    corners = np.array([[0, 0], [1, 0], [0, 1], [1, 1.0]])
    z = np.array([1.0, 0, 0, 1])
    s = tps(corners, z, np.column_stack((gx.ravel(), gy.ravel()))).reshape(gx.shape)
    ax.plot_surface(gx, gy, s, cmap=BLUES, vmin=-0.2, vmax=1.1, edgecolor="white", lw=0.3, alpha=0.9)
    ax.scatter(*corners.T, z, color=C.red, s=45, depthshade=False)
    ax.view_init(28, -115)
    ax.set(xlabel="x", ylabel="y", zlabel="s", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], zticks=[0, 0.5, 1])
    ax.set_title("Four corners held at 1, 0, 0, 1")
    fig.tight_layout()
    save(fig, __file__, "thin_plate_spline_kernel_and_saddle.svg")


def contours(ax, z, levels=np.linspace(-0.6, 1.9, 11)):
    ax.contourf(X, Y, z, levels=levels, cmap=BLUES, extend="both")
    ax.set(aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="x")
    ax.grid(False)


def reconstruction():
    truth = hills(Q[:, 0], Q[:, 1]).reshape(X.shape)
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.5), width_ratios=[1, 1, 1, 1.25])
    contours(axes[0], truth)
    axes[0].set(title="True surface", ylabel="y")
    for ax, n in zip(axes[1:3], (25, 100)):
        p = scattered_sites(n)
        s = tps(p, hills(*p.T), Q).reshape(X.shape)
        contours(ax, s)
        ax.plot(*p.T, "o", color=C.orange, ms=3.5, mec="white", mew=0.4)
        ax.set_title(f"Spline, {n} sites")
    image = axes[3].contourf(X, Y, s - truth, levels=np.linspace(-0.24, 0.24, 13), cmap=DIVERGING)
    axes[3].plot(*p.T, "o", color=C.ink, ms=2)
    axes[3].set(title="Error, 100 sites", aspect="equal", xticks=[0, 0.5, 1], yticks=[0, 0.5, 1], xlabel="x")
    axes[3].grid(False)
    fig.colorbar(image, ax=axes[3], ticks=[-0.2, 0, 0.2])
    fig.tight_layout()
    save(fig, __file__, "thin_plate_spline_reconstruction.svg")


def units():
    p = scattered_sites(50)
    truth = hills(Q[:, 0], Q[:, 1])
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), sharey=True)
    contours(axes[0], truth.reshape(X.shape))
    axes[0].set(title="True surface", ylabel="y")
    for ax, k in zip(axes[1:], (1, 1000)):
        s = tps(p * [k, 1], hills(*p.T), Q * [k, 1])
        contours(ax, s.reshape(X.shape))
        ax.plot(*p.T, "o", color=C.orange, ms=3.5, mec="white", mew=0.4)
        name = "same units" if k == 1 else "x in mm, y in m"
        ax.set_title(f"{name}: rms {np.sqrt(np.mean((s - truth) ** 2)):.3f}")
    fig.tight_layout()
    save(fig, __file__, "thin_plate_spline_units.svg")


def smoothing():
    p = scattered_sites(100)
    z = hills(*p.T) + np.random.default_rng(0).normal(0, 0.15, 100)
    truth = hills(Q[:, 0], Q[:, 1])
    lam = np.geomspace(1e-5, 100, 50)
    fits = [(tps(p, z, p, v), tps(p, z, Q, v)) for v in lam]
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    ax.semilogx(lam, [np.sqrt(np.mean((a - z) ** 2)) for a, _ in fits], "--", color=C.gray, label="misfit to the noisy data")
    ax.semilogx(lam, [np.sqrt(np.mean((b - truth) ** 2)) for _, b in fits], color=C.red, label="error against the true surface")
    ax.set(xlabel=r"smoothing $\lambda$", ylabel="root-mean-square difference", ylim=(0, 0.32),
           title="A little smoothing beats an exact fit")
    ax.legend(loc="upper left")
    save(fig, __file__, "thin_plate_spline_smoothing.svg")


if __name__ == "__main__":
    kernel_and_saddle()
    reconstruction()
    units()
    smoothing()
