import numpy as np
from typing import Callable


def golden_ratio_search(
    f: Callable[[float], float],
    a: float,
    b: float,
    tol: float = 1e-8,
    max_iterations: int = 1000,
) -> float:
    """
    Golden-section search for a minimizer of a unimodal function on [a, b].

    One new function evaluation is made per iteration: the interior point that
    survives a shrink is reused (with its stored value) as the other interior
    point of the smaller interval. Only a tie f(c) == f(d) needs two new ones,
    because the minimum then lies between c and d and both become ends.

    Args:
        f: The function to minimize. Pass its negative to maximize.
        a, b: Ends of the search interval, in either order.
        tol: The search stops when the interval is shorter than this. If [a, b]
            is shorter than 1, tol is taken relative to its length. Rounding in f
            usually limits the accuracy to about 1e-8 times the size of x.
        max_iterations: Largest number of times the interval may be shortened.

    Returns:
        The midpoint of the final interval. If f has several valleys this may
        be any of them.

    Raises:
        ValueError: If f is not a number at some point, or if max_iterations is
            too small.
    """
    a, b = min(float(a), float(b)), max(float(a), float(b))
    gr = (np.sqrt(5) + 1) / 2
    # An interval of a few rounding units cannot be divided any further.
    tol = max(tol * min(1.0, b - a), 4 * np.finfo(float).eps * max(abs(a), abs(b)))
    c = d = None  # None marks an interior point that has to be evaluated
    for _ in range(max_iterations):
        if b - a <= tol:
            return (a + b) / 2
        if c is None:
            c = b - (b - a) / gr
            fc = f(c)
        if d is None:
            d = a + (b - a) / gr
            fd = f(d)
        if fc < fd:
            # Minimum in [a, d]: old c becomes the new d.
            b, d, fd, c = d, c, fc, None
        elif fc > fd:
            # Minimum in [c, b]: old d becomes the new c.
            a, c, fc, d = c, d, fd, None
        elif fc == fd:
            # Minimum in [c, d]: no old point is left inside.
            a, b, c, d = c, d, None, None
        else:
            raise ValueError(f"f is not a number at {c} or {d}.")
    raise ValueError(
        "Golden ratio search did not converge within the maximum number of iterations."
    )
