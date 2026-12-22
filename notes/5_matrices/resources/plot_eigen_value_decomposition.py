"""Figures for eigen_value_decomposition.md. Run: python plot_eigen_value_decomposition.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools"))
from numviz import C, save, use_style

use_style()


def three_steps():
    A = np.array([[4.0, 1.0], [2.0, 3.0]])
    P = np.array([[1.0, -1.0], [1.0, 2.0]])
    P_inv = np.linalg.inv(P)
    t = np.linspace(0, 2 * np.pi, 300)
    circle = np.array([np.cos(t), np.sin(t)])
    x = np.array([1.0, 0.0])
    fig, axes = plt.subplots(1, 4, figsize=(14, 4.1))
    stages = [
        ("Start: x", np.eye(2), P, 1.7),
        ("Apply $P^{-1}$: read off\nthe coordinates", P_inv, np.eye(2), 1.7),
        ("Apply D: stretch each\naxis by 5 and 2", np.diag([5.0, 2.0]) @ P_inv, np.eye(2), 5.2),
        ("Apply P: back to\nordinary coordinates", A, P, 5.2),
    ]
    for ax, (title, M, axes_dirs, lim) in zip(axes, stages):
        for d, color in zip(axes_dirs.T, (C.orange, C.aqua)):
            ax.plot(*np.outer(d, [-9, 9]), color=color, lw=1.6)
        ax.plot(*(M @ circle), color=C.blue)
        ax.plot(*(M @ x), "o", color=C.ink, ms=8, mec="white")
        p = M @ x
        ax.annotate(f"({p[0]:.3g}, {p[1]:.3g})", p, xytext=(-4 if lim > 2 and p[0] > 2 else 8, -16 if p[1] <= 0 else 8),
                    textcoords="offset points", fontsize=11, ha="right" if lim > 2 and p[0] > 2 else "left",
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=1))
        ax.set(xlim=(-lim, lim), ylim=(-lim, lim), aspect="equal", title=title)
    fig.tight_layout()
    save(fig, __file__, "evd_three_steps.svg")


def markov():
    T = np.array([[0.9, 0.5], [0.1, 0.5]])
    k = np.arange(9)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3))
    for p0, color, label in ((1.0, C.blue, "sunny today"), (0.0, C.orange, "rainy today")):
        s, seq = np.array([p0, 1 - p0]), []
        for _ in k:
            seq.append(s[0])
            s = T @ s
        seq = np.array(seq)
        a.plot(k, seq, "o-", color=color, label=label)
        b.semilogy(k, abs(seq - 5 / 6), "o", color=color, label=label)
        b.semilogy(k, abs(p0 - 5 / 6) * 0.4**k, "--", color=C.gray, lw=1.3,
                   label=r"$|p_0-5/6|\cdot 0.4^k$" if p0 else None)
    a.axhline(5 / 6, ls="--", color=C.gray, lw=1.3)
    a.text(8, 0.79, "5/6", color=C.gray, ha="right", va="top")
    a.set(xlabel="days ahead k", ylabel="probability of sun", ylim=(-0.04, 1.06),
          title="Today's weather is soon forgotten")
    a.legend(loc="lower right")
    b.set(xlabel="days ahead k", ylabel="distance from 5/6", title="The second eigenvalue sets the pace")
    b.legend(loc="lower left")
    fig.tight_layout()
    save(fig, __file__, "evd_markov_chain.svg")


def sensitivity():
    rng = np.random.default_rng(0)
    cases = [("Orthogonal eigenvectors", np.array([[1.5, 0.5], [0.5, 1.5]])),
             ("Nearly parallel eigenvectors", np.array([[1.0, 100.0], [0.0, 2.0]]))]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharex=True, sharey=True)
    size = 1e-2
    for ax, (title, M) in zip(axes, cases):
        points = []
        for _ in range(400):
            E = rng.standard_normal((2, 2))
            points.extend(np.linalg.eigvals(M + size * E / np.linalg.norm(E, 2)))
        points = np.array(points)
        kappa = np.linalg.cond(np.linalg.eig(M)[1])
        ax.plot(points.real, points.imag, ".", color=C.orange, ms=3, label="after a perturbation")
        ax.plot([1, 2], [0, 0], "o", color=C.blue, mec="white", ms=9, label="exact eigenvalues")
        ax.set(xlabel="real part", title=rf"{title}, $\kappa(P)$ = {kappa:.0f}")
    axes[0].set_ylabel("imaginary part")
    axes[0].legend(loc="upper left", markerscale=1.2)
    fig.tight_layout()
    save(fig, __file__, "evd_sensitivity.svg")


if __name__ == "__main__":
    three_steps()
    markov()
    sensitivity()
