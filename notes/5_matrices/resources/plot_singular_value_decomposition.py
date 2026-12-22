"""Figures for singular_value_decomposition.md. Run: python plot_singular_value_decomposition.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

SRC = Path(__file__).resolve().parents[3] / "src" / "5_matrices"
sys.path.insert(0, str(SRC / "singular_value_decomposition" / "implementation"))
from singular_value_decomposition import singular_value_decomposition_reduced

use_style()


def scene(n=120):
    """A synthetic grey-scale picture: sky gradient, sun, hills and a tower."""
    y, x = np.mgrid[0:1:n * 1j, 0:1:n * 1j]
    image = 0.9 - 0.45 * y
    image[(x - 0.74) ** 2 + (y - 0.24) ** 2 < 0.11**2] = 1.0
    image[y > 0.68 + 0.09 * np.sin(7 * x)] = 0.38
    image[y > 0.84 - 0.10 * np.cos(4 * x)] = 0.2
    image[(abs(x - 0.27) < 0.055) & (y > 0.3) & (y < 0.8)] = 0.08
    return image


def ellipse():
    A = np.array([[3.0, 0.0], [4.0, 5.0]])
    U, S, Vt = singular_value_decomposition_reduced(A)
    U, Vt = U * np.sign(U[0]), np.sign(U[0])[:, None] * Vt
    t = np.linspace(0, 2 * np.pi, 300)
    circle = np.array([np.cos(t), np.sin(t)])
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.2))
    eig = [np.array([0.0, 1.0]), np.array([1.0, -2.0]) / np.sqrt(5)]
    for ax, M, lim, names in ((axes[0], np.eye(2), 1.6, ("$v_1$", "$v_2$")),
                              (axes[1], A, 7.6, (r"$\sigma_1u_1$", r"$\sigma_2u_2$"))):
        ax.plot(*(M @ circle), color=C.blue)
        for e in eig:
            ax.plot(*np.outer(e, [-12, 12]), ":", color=C.gray, lw=1.6)
        for v, color, name in zip(Vt, (C.orange, C.aqua), names):
            w = M @ v
            ax.annotate("", w, xytext=(0, 0), arrowprops=dict(
                arrowstyle="-|>", color=color, lw=2, shrinkA=0, shrinkB=0))
            ax.text(*(w + w / np.linalg.norm(w) * lim * 0.14), name, color=color, fontsize=14,
                    ha="center", va="center", bbox=dict(fc="white", ec="none", pad=1))
        ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal", xlabel="first component")
    axes[0].set(ylabel="second component", title="Perpendicular inputs")
    axes[1].text(3.4, -5.6, "eigenvector\ndirections", color=C.gray)
    axes[1].set_title("Perpendicular outputs: the ellipse's axes")
    fig.tight_layout()
    save(fig, __file__, "svd_circle_to_ellipse.svg")


def pictures():
    image = scene()
    U, S, Vt = singular_value_decomposition_reduced(image)
    s = np.diag(S)
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.7))
    for ax, k in zip(axes, (1, 5, 20, None)):
        approx = image if k is None else U[:, :k] * s[:k] @ Vt[:k]
        ax.imshow(approx, cmap="gray", vmin=0, vmax=1)
        if k is None:
            ax.set_title("Original: 14400 numbers")
        else:
            ax.set_title(f"Rank {k}: {k * 241} numbers")
        ax.axis("off")
    fig.tight_layout()
    save(fig, __file__, "svd_image_ranks.png")


def spectrum():
    image = scene()
    U, S, Vt = singular_value_decomposition_reduced(image)
    s = np.diag(S)
    ks = np.arange(1, 51)
    two = [np.linalg.norm(image - U[:, :k] * s[:k] @ Vt[:k], 2) for k in ks]
    fro = [np.linalg.norm(image - U[:, :k] * s[:k] @ Vt[:k]) for k in ks]
    fig, ax = plt.subplots(figsize=(7.6, 4.5))
    tail = np.sqrt(np.cumsum(s[::-1] ** 2)[::-1])
    ax.semilogy(ks, s[ks], color=C.blue, label=r"theory: $\sigma_{k+1}$")
    ax.semilogy(ks[::3], two[::3], "o", color=C.orange, ms=6, label="measured 2-norm error")
    ax.semilogy(ks, tail[ks], "--", color=C.blue, label=r"theory: $\sqrt{\sigma_{k+1}^2+\sigma_{k+2}^2+\cdots}$")
    ax.semilogy(ks[::3], fro[::3], "s", color=C.aqua, ms=6, label="measured Frobenius error")
    ax.set(xlabel="rank kept, k", ylabel="approximation error",
           title="The error is exactly what was thrown away")
    ax.legend()
    save(fig, __file__, "svd_truncation_error.svg")


def gram_loss():
    eps = np.logspace(-14, 0, 57)
    direct, gram = [], []
    for e in eps:
        A = np.array([[1.0, 1.0], [e, 0.0], [0.0, e]])
        direct.append(np.linalg.svd(A, compute_uv=False)[1])
        gram.append(np.sqrt(max(np.linalg.eigvalsh(A.T @ A)[0], 0.0)))
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    gram = np.array(gram)
    ax.loglog(eps, eps, color=C.gray, lw=1.2, label="exact")
    ax.loglog(eps, direct, "o", ms=6, color=C.aqua, label="SVD of A")
    ax.loglog(eps, np.where(gram > 0, gram, np.nan), "x", ms=7, mew=2, color=C.red,
              label=r"square root of eigenvalue of $A^TA$")
    lost = gram == 0
    ax.plot(eps[lost], np.full(lost.sum(), 1e-15), "|", color=C.red, ms=9)
    ax.text(4e-13, 3.4e-15, "computed as exactly zero", color=C.red, fontsize=10)
    ax.set(xlabel=r"$\delta$", ylabel="smaller singular value", ylim=(4e-16, 3),
           title=r"Forming $A^TA$ destroys small singular values")
    ax.legend(loc="upper left")
    save(fig, __file__, "svd_gram_matrix_loss.svg")


if __name__ == "__main__":
    ellipse()
    pictures()
    spectrum()
    gram_loss()
