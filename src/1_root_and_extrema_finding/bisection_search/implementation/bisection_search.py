# bisection_search.py
import numpy as np
from typing import Callable


def bisection_search(
    f: Callable[[float], float],
    a: float,
    b: float,
    tol: float = 1e-8,
    max_iterations: int = 1000,
) -> float:
    """
    Find a root of a continuous function by halving a bracket [a, b].

    Only the signs of f are used, so multiplying f by a constant changes nothing.
    What is located is a sign change: for a discontinuous f that can be a pole
    or a jump instead of a root.

    Args:
        f: The function whose root is wanted.
        a, b: Ends of the bracket, in either order. f must have opposite signs there.
        tol: Largest accepted distance between the result and the root. For a
            bracket shorter than 1 it is taken relative to the bracket's length,
            so that problems posed in small units work as well.
        max_iterations: Largest number of midpoints to try.

    Returns:
        A point within the tolerance of a root, or as close as floating-point
        numbers allow.

    Raises:
        ValueError: If f does not have opposite signs at a and b, if f is not a
            number at a midpoint, or if max_iterations is too small.
    """
    a, b = min(float(a), float(b)), max(float(a), float(b))
    fa, fb = f(a), f(b)
    if fa == 0:
        return a
    if fb == 0:
        return b
    # Compare signs: the product fa * fb of two tiny values underflows to zero.
    if not np.sign(fa) * np.sign(fb) < 0:
        raise ValueError(
            "Function must have opposite signs at endpoints a and b, "
            f"but f({a}) = {fa} and f({b}) = {fb}."
        )

    tol = tol * min(1.0, b - a)
    for _ in range(max_iterations):
        c = (a + b) / 2
        fc = f(c)
        if np.isnan(fc):
            raise ValueError(f"f({c}) is not a number, so the bracket cannot be halved.")
        # c equals an end when no floating-point number is left between a and b.
        if fc == 0 or (b - a) / 2 < tol or c in (a, b):
            return c
        if np.sign(fc) == np.sign(fa):
            a = c
        else:
            b = c

    raise ValueError(
        "Bisection method did not converge within the maximum number of iterations."
    )
