"""Figures for qr_method.md. Run: python plot_qr_method.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import BLUES, C, save, use_style

SRC = Path(__file__).resolve().parents[3] / "src" / "5_matrices"
sys.path.insert(0, str(SRC / "qr_method" / "implementation"))
from qr_method import _eigenvalues_2x2, _shifted_qr_step
from scipy.linalg import hessenberg

use_style()


def test_matrix():
    """Nonsymmetric 6x6 matrix with eigenvalues 1, 2, 4, 7, 11, 16."""
    rng = np.random.default_rng(1)
    S = np.eye(6) + 0.35 * rng.standard_normal((6, 6))
    return S @ np.diag([1.0, 2, 4, 7, 11, 16]) @ np.linalg.inv(S)


def qr_step(A):
    Q, R = np.linalg.qr(A)
    return R @ Q


def heatmaps():
    A = test_matrix()
    fig, axes = plt.subplots(1, 4, figsize=(13, 3.9), layout="constrained")
    k = 0
    for ax, stop in zip(axes, (0, 3, 10, 30)):
        while k < stop:
            A, k = qr_step(A), k + 1
        im = ax.imshow(np.log10(np.abs(A) + 1e-300), cmap=BLUES, vmin=-6, vmax=1.3)
        for i in range(6):
            ax.text(i, i, f"{A[i, i]:.3g}", color="white", ha="center", va="center", fontsize=9.5)
        ax.set(title="Start" if k == 0 else f"After {k} steps", xticks=[], yticks=[])
        ax.grid(False)
        ax.spines[:].set_visible(False)
    bar = fig.colorbar(im, ax=axes, shrink=0.85, extend="min")
    bar.set_ticks([-6, -4, -2, 0], labels=["$10^{-6}$", "$10^{-4}$", "$10^{-2}$", "$1$"])
    bar.set_label("size of entry")
    save(fig, __file__, "qr_method_heatmaps.svg")


def shifts():
    H = hessenberg(test_matrix())
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.4))
    A, plain = H.copy(), []
    B, shifted = H.copy(), []
    for _ in range(41):
        plain.append(abs(np.diag(A, -1)))
        A = qr_step(A)
    for _ in range(12):
        shifted.append(abs(B[-1, -2]))
        if shifted[-1] < 1e-14:
            break
        B = _shifted_qr_step(B)
    plain = np.array(plain)
    lam = np.array([16, 11, 7, 4, 2, 1.0])
    k = np.arange(41)
    for i, color in ((0, C.blue), (2, C.aqua), (4, C.orange)):
        a.semilogy(k, plain[:, i], color=color,
                   label=f"below entry {i + 1}: ratio {lam[i + 1]:.0f}/{lam[i]:.0f}")
        a.semilogy(k, plain[25, i] * (lam[i + 1] / lam[i]) ** (k - 25.0), ":", color=C.gray, lw=1.4,
                   label="predicted decay" if i == 4 else None)
    a.set(xlabel="unshifted QR step", ylabel="subdiagonal entry", ylim=(1e-13, 1e3),
          title="Each entry decays at its own ratio")
    a.legend(loc="lower left", fontsize=10)
    b.semilogy(k[:16], plain[:16, 4], "o-", ms=5, color=C.orange, label="no shift")
    b.semilogy(range(len(shifted)), shifted, "o-", ms=5, color=C.violet, label="Wilkinson shift")
    b.axhline(1e-8, ls="--", color=C.gray, lw=1.2)
    b.text(15, 1.6e-8, "deflation tolerance", color=C.gray, ha="right")
    b.set(xlabel="QR step", ylabel="last subdiagonal entry", title="A shift finishes in a few steps")
    b.legend(loc="lower right")
    fig.tight_layout()
    save(fig, __file__, "qr_method_shifts.svg")
    return shifted


def complex_pair():
    A = np.array([[1.0, -2.0, 1.0], [2.0, 2.0, 0.5], [0.3, 0.2, 0.5]])
    diag, real = [], []
    for _ in range(31):
        diag.append([A[0, 0], A[1, 1], A[2, 2]])
        real.append(np.real(_eigenvalues_2x2(A[:2, :2])[0]))
        A = qr_step(A)
    diag = np.array(diag)
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    k = range(31)
    ax.plot(k, diag[:, 0], "o-", ms=4, lw=1.2, color=C.orange, label="entry (1,1)")
    ax.plot(k, diag[:, 1], "o-", ms=4, lw=1.2, color=C.violet, label="entry (2,2)")
    ax.plot(k, diag[:, 2], "o-", ms=4, lw=1.2, color=C.aqua, label="entry (3,3): real eigenvalue")
    ax.plot(k, real, "--", color=C.blue, label="real part from the 2×2 block")
    ax.set(xlabel="unshifted QR step", ylabel="diagonal entry", ylim=(-0.2, 3.2),
           title="A complex pair never settles on the diagonal")
    ax.legend(loc="upper right", ncol=2, fontsize=9.5)
    save(fig, __file__, "qr_method_complex_pair.svg")


if __name__ == "__main__":
    heatmaps()
    shifts()
    complex_pair()
