"""Tabulating an integral that has no formula, with the trapezoidal rule.

The area under the bell curve from 0 to x cannot be written with elementary
functions. Calling the rule once for every x gives it as a new function, and
four panels are enough to follow the exact curve closely.

Run: python plot.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.trapezoid_rule import trapezoid_rule
from numviz import C, use_style


def main():
    use_style()
    x = np.linspace(0, 4, 81)
    exact = norm.cdf(x) - 0.5

    fig, (left, right) = plt.subplots(1, 2, figsize=(11.5, 4.4), layout="constrained")
    left.plot(x, exact, color=C.blue, lw=4, alpha=0.5, label="exact")
    for n, color in ((1, C.red), (2, C.aqua), (4, C.orange)):
        area = np.array([trapezoid_rule(norm.pdf, 0, b, n) for b in x])
        left.plot(x, area, color=color, lw=1.8, label=f"{n} panel{'s' if n > 1 else ''}")
        if n > 1:  # the error of a single panel would dwarf the others
            right.plot(x, area - exact, color=color, lw=1.8)
        print(f"n = {n}: largest error {np.max(np.abs(area - exact)):.4f}")
    left.set(xlabel="upper limit x", ylabel="area from 0 to x", title="Area under the bell curve")
    left.legend(loc="lower right")
    right.axhline(0, color=C.gray, lw=1)
    right.set(xlabel="upper limit x", ylabel="computed minus exact", title="Error with two and with four panels")
    plt.show()


if __name__ == "__main__":
    main()
