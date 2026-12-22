"""An interpolating polynomial knows nothing beyond its last node.

Eight samples of a cosine determine a polynomial that is excellent between the
samples. A short distance outside them it leaves the cosine for good.

Run: python example.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.lagrange_polynomial import lagrange_polynomial
from numviz import C, use_style


def main():
    use_style()
    nodes = np.linspace(0, 7, 8)
    x = np.linspace(-2, 9, 400)
    p = np.array([lagrange_polynomial(nodes, np.cos(nodes), q) for q in x])
    error = np.abs(p - np.cos(x))
    inside = (x >= 0) & (x <= 7)
    print(f"largest error between the nodes: {error[inside].max():.3f}")
    print(f"error at x = 9                 : {error[-1]:.1f}")

    fig, ax = plt.subplots(layout="constrained")
    ax.axvspan(0, 7, color=C.light, alpha=0.35, lw=0)
    ax.plot(x, np.cos(x), color=C.blue, lw=4, alpha=0.4, label="cos x")
    ax.plot(x, p, color=C.orange, label="polynomial of degree 7")
    ax.plot(nodes, np.cos(nodes), "o", color=C.ink, label="samples")
    ax.set(xlabel="x", ylabel="y", xlim=(-2, 9), ylim=(-3, 4))
    ax.set_title("Good between the samples, useless outside")
    ax.legend(loc="upper center", ncol=3)
    plt.show()


if __name__ == "__main__":
    main()
