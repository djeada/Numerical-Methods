"""What Gaussian bells do in a gap between the data.

The samples come in two groups with nothing in between. Narrow bells die out
in the gap, and the interpolant sinks to zero there, although every sample is
near one. Wider bells reach across. The data are matched in both cases, so
checking the fit at the samples would not reveal the difference.

Run: python plot_gaussian_rbf.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.gaussian_rbf import GaussianRBFInterpolator
from numviz import C, use_style


def main():
    use_style()
    nodes = np.array([0.0, 0.5, 1.0, 1.5, 4.5, 5.0, 5.5, 6.0])
    values = 1 + 0.15 * np.sin(2 * nodes)
    x = np.linspace(-0.3, 6.3, 500)

    fig, ax = plt.subplots(layout="constrained")
    ax.axvspan(1.5, 4.5, color=C.light, alpha=0.35, lw=0)
    ax.plot(x, 1 + 0.15 * np.sin(2 * x), color=C.blue, lw=4, alpha=0.4, label="true function")
    for epsilon, color in ((2.0, C.red), (0.5, C.orange)):
        s = GaussianRBFInterpolator(nodes, values, epsilon)
        misfit = np.abs(s(nodes) - values).max()
        print(f"epsilon {epsilon}: misfit at the samples {misfit:.0e}, value in the gap {s(3.0):.2f}")
        ax.plot(x, s(x), color=color, label=rf"$\varepsilon$ = {epsilon}")
    ax.plot(nodes, values, "o", color=C.ink, label="samples")
    ax.set(xlabel="x", ylabel="y", ylim=(-0.2, 1.7), title="Narrow bells cannot cross the gap")
    ax.legend(loc="upper center", ncol=4, fontsize=10)
    plt.show()


if __name__ == "__main__":
    main()
