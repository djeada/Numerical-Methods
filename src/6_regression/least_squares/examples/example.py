"""Weighing three stones seven times.

The scale shows a random error of about one gram. Weighing the stones together
in all combinations gives seven equations for three unknowns. Least squares uses
all of them, and its answer is more accurate than weighing each stone once.

Run: python example.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from implementation.least_squares import least_squares


def main():
    weights = np.array([52.0, 87.0, 31.0])
    # Each row says which stones lie on the scale.
    on_scale = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 0], [1, 0, 1], [0, 1, 1], [1, 1, 1]])
    rng = np.random.default_rng(1)
    readings = on_scale @ weights + rng.normal(0, 1, 7)
    fitted = least_squares(on_scale, readings)

    print("on the scale   reading   residual")
    for row, r, e in zip(on_scale, readings, readings - on_scale @ fitted):
        print(f"{'+'.join(np.array(list('ABC'))[row == 1]):>12} {r:9.2f} {e:10.2f}")
    print("\nstone   true   weighed once   least squares")
    for name, true, single, best in zip("ABC", weights, readings, fitted):
        print(f"{name:>5} {true:6.1f} {single:14.2f} {best:15.2f}")

    # One lucky example proves nothing, so repeat it many times.
    all_readings = (on_scale @ weights)[:, None] + rng.normal(0, 1, (7, 10_000))
    all_fitted = least_squares(on_scale, all_readings)
    print("\ntypical error in 10 000 repeats")
    print(f"  weighed once : {np.std(all_readings[:3] - weights[:, None]):.2f} g")
    print(f"  least squares: {np.std(all_fitted - weights[:, None]):.2f} g")


if __name__ == "__main__":
    main()
