"""Cross-validation gives a slightly different answer for every split.

The same 20 points are divided into five folds in 40 random ways. Each split
ranks the polynomial degrees anew. The scores of simple models hardly change;
those of flexible models depend heavily on which points were left out.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import ScalarFormatter

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.regression_methods_comparison import (
    cross_validate_methods,
    polynomial_fit_predict,
    rank_methods,
)
from numviz import C, use_style


def main():
    use_style()
    rng = np.random.default_rng(42)
    x = np.linspace(0, 5, 20)
    y = np.sin(x) + rng.normal(0, 0.2, 20)
    degrees = np.arange(1, 9)
    models = {int(d): polynomial_fit_predict(d) for d in degrees}

    splits = [cross_validate_methods(x, y, models, n_folds=5, seed=s) for s in range(40)]
    scores = np.array([[split[d]["rmse"] for d in models] for split in splits])
    winners = [rank_methods(split)[0][0] for split in splits]
    print("degree   median score   best in")
    for d, median in zip(models, np.median(scores, axis=0)):
        print(f"{d:6d} {median:14.3f} {winners.count(d):6d} of 40 splits")

    fig, ax = plt.subplots(layout="constrained")
    shift = rng.uniform(-0.12, 0.12, scores.shape)
    ax.plot(degrees + shift, scores, "o", color=C.violet, ms=4, alpha=0.4, mew=0)
    ax.plot(degrees, np.median(scores, axis=0), "o-", color=C.orange, label="median of 40 splits")
    ax.plot([], [], "o", color=C.violet, ms=4, label="one split")
    ax.set_yscale("log")
    ax.set_yticks([0.2, 0.5, 1, 2, 5])
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.minorticks_off()
    ax.set(xlabel="degree", ylabel="cross-validated RMSE", title="Flexible models get an uncertain verdict")
    ax.legend(loc="upper left")
    plt.show()


if __name__ == "__main__":
    main()
