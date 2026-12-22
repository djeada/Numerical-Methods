"""Figures for least_squares.md. Run: python plot_least_squares.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import BLUES, C, save, use_style
from verify_examples import huber_fit, outlier_data

use_style()


def squares_and_bowl():
    x, y = np.arange(4.0), np.array([1.0, 2, 2, 4])
    t = np.array([-0.4, 3.6])
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 4.3))
    for ax, (b0, b1), title in zip(axes, ((1.7, 0.35), (0.9, 0.9)), ("A poor line", "The least-squares line")):
        ax.plot(t, b0 + b1 * t, color=C.orange)
        rss = 0
        for u, v in zip(x, y):
            r = v - (b0 + b1 * u)
            rss += r**2
            ax.add_patch(Rectangle((u, min(v, v - r)), -abs(r) if u == 3 else abs(r), abs(r), color=C.red, alpha=0.25, lw=0))
            ax.plot([u, u], [v - r, v], color=C.red, lw=1.6)
        ax.plot(x, y, "o", color=C.ink, zorder=5)
        ax.set(xlabel="x", xlim=(-0.4, 3.7), ylim=(0.4, 4.5), aspect="equal", title=f"{title}: RSS = {rss:.2f}")
    axes[0].set_ylabel("y")
    g0, g1 = np.meshgrid(np.linspace(-0.6, 2.4, 150), np.linspace(0, 1.8, 150))
    rss = sum((v - g0 - g1 * u) ** 2 for u, v in zip(x, y))
    ax = axes[2]
    box = dict(facecolor="white", edgecolor="none", pad=1.5)
    ax.contour(g0, g1, rss, levels=[0.8, 1.2, 2, 3.5, 6, 10, 16], cmap=BLUES.reversed(), linewidths=1.5)
    ax.plot(1.7, 0.35, "o", color=C.red, mec="white", ms=9)
    ax.plot(0.9, 0.9, "o", color=C.orange, mec="white", ms=9)
    ax.annotate("poor line", (1.7, 0.35), xytext=(0.95, 0.12), color=C.red, bbox=box)
    ax.annotate("minimum", (0.9, 0.9), xytext=(1.35, 1.5), color=C.orange, bbox=box,
                arrowprops=dict(arrowstyle="->", color=C.orange))
    ax.set(xlabel=r"intercept $\beta_0$", ylabel=r"slope $\beta_1$", title="Every line is a point in a bowl")
    fig.tight_layout()
    save(fig, __file__, "least_squares_squares_and_bowl.svg")


def projection():
    y, fit = np.array([1.0, 3, 2]), np.array([1.5, 2, 2.5])
    one, x = np.ones(3), np.array([0.0, 1, 2])
    fig = plt.figure(figsize=(7.4, 5.4))
    ax = fig.add_subplot(projection="3d", proj_type="ortho")
    a, b = np.meshgrid([0, 2.6], [-0.6, 1.0])
    ax.plot_surface(*[a * one[i] + b * x[i] for i in range(3)], color=C.blue, alpha=0.18)
    for v, color in ((y, C.ink), (fit, C.orange)):
        ax.quiver(0, 0, 0, *v, color=color, arrow_length_ratio=0.07, lw=2.2)
    ax.plot(*zip(fit, y), color=C.red, lw=2.6)
    up, back = (y - fit) / np.linalg.norm(y - fit) * 0.2, -fit / np.linalg.norm(fit) * 0.2
    ax.plot(*np.array([fit + up, fit + up + back, fit + back]).T, color=C.gray, lw=1.3)
    ax.text(*(0.62 * y + up), r"data $\mathbf{y}$", color=C.ink, fontsize=13, ha="right")
    ax.text(*(0.72 * fit - 1.6 * up), r"fit $X\hat{\beta}$", color=C.orange, fontsize=13)
    ax.text(*((fit + y) / 2 - 1.2 * back), r"residual $\mathbf{r}$", color=C.red, fontsize=13, ha="right")
    ax.text2D(0.3, 0.86, "column space of X", color=C.blue, fontsize=12, transform=ax.transAxes)
    ax.view_init(30, 170)
    ax.set(xlabel="value at x = 0", ylabel="value at x = 1", zlabel="value at x = 2",
           xlim=(0, 3.3), ylim=(0, 3.3), zlim=(0, 3.3), xticks=range(4), yticks=range(4), zticks=range(4))
    ax.set_box_aspect((1, 1, 1))
    ax.set_title("The fit is the shadow of the data")
    save(fig, __file__, "least_squares_projection.svg")


def conditioning():
    t = np.linspace(0, 1, 50)
    kappa, normal, qr = [], [], []
    for degree in range(1, 14):
        X = np.vander(t, degree + 1, increasing=True)
        truth = np.ones(degree + 1)
        y = X @ truth
        Q, R = np.linalg.qr(X)
        kappa.append(np.linalg.cond(X))
        normal.append(np.max(np.abs(np.linalg.solve(X.T @ X, X.T @ y) - truth)))
        qr.append(np.max(np.abs(np.linalg.solve(R, Q.T @ y) - truth)))
    kappa, eps = np.array(kappa), np.finfo(float).eps
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    ax.loglog(kappa, eps * kappa**2, ":", color=C.gray, label=r"$\varepsilon\,\kappa^2$")
    ax.loglog(kappa, eps * kappa, "--", color=C.gray, label=r"$\varepsilon\,\kappa$")
    ax.loglog(kappa, np.maximum(normal, eps), "o-", color=C.red, label="normal equations")
    ax.loglog(kappa, qr, "s-", color=C.aqua, label="QR factorization")
    ax.set(xlabel=r"condition number $\kappa$ of X (degrees 1 to 13)", ylabel="largest coefficient error",
           ylim=(1e-16, 1e4), title="Normal equations lose digits twice as fast")
    ax.legend(loc="upper left")
    save(fig, __file__, "least_squares_conditioning.svg")


def outlier():
    x, y = outlier_data()
    X = np.column_stack((np.ones_like(x), x))
    t = np.array([-0.4, 9.4])
    clean = np.linalg.lstsq(X[:-1], y[:-1], rcond=None)[0]
    fig, ax = plt.subplots(figsize=(7.4, 4.5))
    ax.plot(t, clean @ [np.ones(2), t], "--", color=C.gray, label="without the bad point")
    ax.plot(t, np.linalg.lstsq(X, y, rcond=None)[0] @ [np.ones(2), t], color=C.orange, label="least squares")
    ax.plot(t, huber_fit(X, y) @ [np.ones(2), t], color=C.aqua, label="Huber loss")
    ax.plot(x[:-1], y[:-1], "o", color=C.ink)
    ax.plot(x[-1], y[-1], "o", color=C.red, mec="white", ms=10)
    ax.set(xlabel="x", ylabel="y", ylim=(-1.5, 15), title="One bad reading tilts the whole line")
    ax.legend(loc="upper left")
    save(fig, __file__, "least_squares_outlier.svg")


if __name__ == "__main__":
    squares_and_bowl()
    projection()
    conditioning()
    outlier()
