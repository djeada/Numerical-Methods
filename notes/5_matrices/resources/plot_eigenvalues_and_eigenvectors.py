"""Figures for eigenvalues_and_eigenvectors.md. Run: python plot_eigenvalues_and_eigenvectors.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

SRC = Path(__file__).resolve().parents[3] / "src" / "5_matrices"
sys.path.insert(0, str(SRC / "eigenvalues_and_eigenvectors" / "implementation"))
from eigenvalues_and_eigenvectors import find_eigenvalues

use_style()
A = np.array([[4.0, 1.0], [2.0, 3.0]])
V1, V2 = np.array([1, 1]) / np.sqrt(2), np.array([1, -2]) / np.sqrt(5)


def arrow(ax, v, color, **kw):
    ax.annotate("", v, xytext=(0, 0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=2, shrinkA=0, shrinkB=0, **kw))


def before_and_after():
    t = np.linspace(0, 2 * np.pi, 300)
    circle = np.array([np.cos(t), np.sin(t)])
    other = np.array([np.cos(np.radians(150)), np.sin(np.radians(150))])
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.2))
    for ax, M, lim in ((axes[0], np.eye(2), 1.6), (axes[1], A, 5.4)):
        ax.plot(*(M @ circle), color=C.blue)
        for v, color, name in ((V1, C.orange, "v_1"), (V2, C.aqua, "v_2"), (other, C.gray, "x")):
            ax.plot(*np.outer(v, [-9, 9]), ":", color=color, lw=1.2)
            w = M @ v
            arrow(ax, w, color)
            label = f"${name}$" if M is not A else f"$A{name}$"
            ax.text(*(w + w / np.linalg.norm(w) * lim * 0.13), label, color=color, fontsize=14,
                    ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1.5))
        ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal", xlabel="first component")
    axes[0].set(ylabel="second component", title="Before: vectors of length 1")
    axes[1].set_title("After multiplying by A")
    fig.tight_layout()
    save(fig, __file__, "eigenvectors_before_after.svg")


def turning_angle():
    deg = np.linspace(0, 180, 721)
    x = np.array([np.cos(np.radians(deg)), np.sin(np.radians(deg))])
    y = A @ x
    turn = np.degrees(np.arctan2(x[0] * y[1] - x[1] * y[0], (x * y).sum(0)))
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    ax.axhline(0, color=C.gray, lw=1)
    ax.plot(deg, turn, color=C.blue)
    for a, color, text, pos in ((45, C.orange, "$v_1$: 45°, stretched by 5", (56, 17)),
                                (np.degrees(np.arctan2(2, -1)), C.aqua, "$v_2$: 116.6°, stretched by 2", (128, -12))):
        ax.plot(a, 0, "o", color=color, mec="white", ms=10)
        ax.annotate(text, (a, 0), xytext=pos, color=color,
                    arrowprops=dict(arrowstyle="->", color=color, shrinkB=6))
    ax.set(xlabel="direction of x (degrees)", ylabel="angle from x to Ax (degrees)",
           title="Only two directions are not turned", xticks=range(0, 181, 30))
    save(fig, __file__, "eigenvectors_turning_angle.svg")


def polynomial_trouble():
    sizes = np.arange(3, 27)
    poly, qr = [], []
    for n in sizes:
        exact = np.arange(1, n + 1.0)
        H = np.eye(n) - 2.0 / n * np.ones((n, n))
        M = H @ np.diag(exact) @ H
        M = (M + M.T) / 2
        poly.append(np.abs(np.sort(find_eigenvalues(M)) - exact).max())
        qr.append(np.abs(np.linalg.eigvalsh(M) - exact).max())
    roots = find_eigenvalues(np.diag(np.arange(1, 26.0)))
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4))
    a.semilogy(sizes, poly, "o-", ms=5, color=C.orange)
    a.semilogy(sizes, qr, "o-", ms=5, color=C.aqua)
    a.text(12.2, 2e-2, "roots of the\npolynomial", color=C.orange, ha="right")
    a.text(17, 3e-13, "NumPy eigvalsh", color=C.aqua)
    a.set(xlabel="matrix size n", ylabel="largest eigenvalue error", ylim=(1e-16, 1e2),
          title="The polynomial route loses its digits")
    b.plot(np.arange(1, 26), np.zeros(25), "o", color=C.blue, ms=5, label="true eigenvalues")
    b.plot(roots.real, roots.imag, "x", color=C.red, ms=8, mew=2, label="computed roots")
    b.set(xlabel="real part", ylabel="imaginary part", ylim=(-5, 6.5), title="n = 25: real eigenvalues turn complex")
    b.legend(loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "eigenvalues_polynomial_trouble.svg")


if __name__ == "__main__":
    before_and_after()
    turning_angle()
    polynomial_trouble()
