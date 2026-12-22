"""Figures for matrix_methods.md. Run: python plot_matrix_methods.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def columns():
    A = np.array([[4.0, 1.0], [2.0, 3.0]])
    square = np.array([[0, 1, 1, 0, 0], [0, 0, 1, 1, 0.0]])
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.9))
    for ax, M, names, title in (
        (axes[0], np.eye(2), ("$e_1$", "$e_2$"), "Unit square, area 1"),
        (axes[1], A, ("first column\n(4, 2)", "second column\n(1, 3)"), "Its image under A, area 10"),
    ):
        ax.fill(*(M @ square), color=C.blue, alpha=0.13)
        ax.plot(*(M @ square), color=C.blue)
        for w, color, name, below in zip(M.T, (C.orange, C.aqua), names, (True, False)):
            ax.annotate("", w, xytext=(0, 0), arrowprops=dict(
                arrowstyle="-|>", color=color, lw=2.5, shrinkA=0, shrinkB=0))
            ax.annotate(name, w, xytext=(6, -6) if below else (6, 6), textcoords="offset points",
                        color=color, ha="left" if below else "right", va="top" if below else "bottom", fontsize=12)
        ax.set(xlim=(-1.2, 5.6), ylim=(-0.9, 5.9), aspect="equal", title=title, xlabel="first component")
    axes[0].set_ylabel("second component")
    fig.tight_layout()
    save(fig, __file__, "matrix_columns.svg")


def chain():
    n = 10
    K = 2 * np.eye(n) - np.eye(n, k=1) - np.eye(n, k=-1)
    lam, V = np.linalg.eigh(K)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.4, 4.5))
    where = np.arange(n + 2)
    for i, color, name in ((0, C.blue, "slowest"), (n - 1, C.orange, "fastest")):
        v = V[:, i] * np.sign(V[0, i])
        a.plot(where, np.concatenate([[0], v, [0]]), "o-", color=color,
               label=rf"{name}: $\lambda$ = {lam[i]:.4f}")
    a.axhline(0, color=C.gray, lw=0.8)
    a.set(xlabel="mass number (0 and 11 are the walls)", ylabel="displacement", ylim=(-0.5, 0.75),
          title="The slowest and fastest vibrations")
    a.legend(loc="upper right")
    ramp, ones = np.arange(1.0, n + 1), np.ones(n)
    runs = [(K, ramp, lam[-1], C.orange, "power method"),
            (K, ones, lam[-1], C.red, "power method, start (1,...,1)"),
            (np.linalg.inv(K), ramp, lam[0], C.aqua, "inverse iteration, shift 0"),
            (np.linalg.inv(K - 0.1 * np.eye(n)), ramp, lam[0], C.violet, "inverse iteration, shift 0.1")]
    for M, x, target, color, name in runs:
        errors = []
        for _ in range(121):
            x = x / np.linalg.norm(x)
            errors.append(abs(x @ K @ x - target))
            x = M @ x
        errors = np.array(errors)
        stop = np.argmax(errors < 1e-12) if np.any(errors < 1e-12) else len(errors)
        b.semilogy(range(stop), errors[:stop], color=color, label=name)
    b.set(xlabel="iteration", ylabel="eigenvalue error", ylim=(1e-12, 1e5), title="Same matrix, very different speeds")
    b.set_yticks([1e-12, 1e-9, 1e-6, 1e-3, 1])
    b.legend(loc="upper right", fontsize=10)
    fig.tight_layout()
    save(fig, __file__, "matrix_methods_chain.svg")


if __name__ == "__main__":
    columns()
    chain()
