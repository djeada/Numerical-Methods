"""Eigenvalues of random matrices fill a disc, computed with the shifted QR algorithm.

The entries are independent normal numbers divided by sqrt(n). A random real
matrix has mostly complex eigenvalues, in conjugate pairs, and as n grows they
spread evenly over the unit disc (the circular law).

Run: python plot.py (from any folder)
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]

from implementation.qr_method import qr_algorithm_with_shifts  # noqa: E402
from numviz import C, use_style  # noqa: E402


def main():
    use_style()
    rng = np.random.default_rng(0)
    n, matrices = 40, 12
    values = []
    worst = 0.0
    for _ in range(matrices):
        A = rng.normal(size=(n, n)) / np.sqrt(n)
        computed = qr_algorithm_with_shifts(A)
        reference = np.linalg.eigvals(A)
        worst = max(worst, max(np.abs(computed - z).min() for z in reference))
        values.extend(computed)
    values = np.array(values)
    print(f"{len(values)} eigenvalues, largest difference from numpy {worst:.0e}")
    print(f"real: {np.mean(values.imag == 0):.0%}, inside the unit circle: {np.mean(np.abs(values) <= 1):.0%}")

    angle = np.linspace(0, 2 * np.pi, 300)
    real = values.imag == 0
    fig, ax = plt.subplots(figsize=(6.2, 6.2))
    ax.plot(np.cos(angle), np.sin(angle), "--", lw=1.5, color=C.gray)
    ax.plot(values[~real].real, values[~real].imag, ".", color=C.violet, label="complex pairs")
    ax.plot(values[real].real, values[real].imag, ".", color=C.orange, label="real")
    ax.set(xlim=(-1.3, 1.3), ylim=(-1.3, 1.45), aspect="equal", xlabel="real part",
           ylabel="imaginary part", title=f"Eigenvalues of {matrices} random {n} × {n} matrices")
    ax.legend(loc="upper right", ncol=2)
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
