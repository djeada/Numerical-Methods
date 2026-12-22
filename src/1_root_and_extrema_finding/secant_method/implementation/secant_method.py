# secant_method.py
import numpy as np
from typing import Callable

EPS = np.finfo(float).eps


def secant_method(
    f: Callable[[float], float],
    x0: float,
    x1: float,
    tol: float = 1e-6,
    max_iterations: int = 100000,
) -> float:
    """
    Find a root of f by following the line through the two latest points to zero.

    Each iteration costs one new function value. One more is spent whenever a
    step is short, to make sure that a root and not a flat stretch was reached.

    Args:
        f: The function whose root is wanted.
        x0, x1: Two different starting guesses. They need not enclose the root.
        tol: Stop when a step is shorter than this, in the units of x.
        max_iterations: Largest number of secant steps.

    Returns:
        The estimated root.

    Raises:
        ValueError: If the secant line is horizontal, if an iterate is not
            finite, if the iteration gets stuck away from a root, or if no root
            is confirmed within max_iterations.
    """
    x0, x1 = np.float64(1) * x0, np.float64(1) * x1  # double precision
    f0, f1 = f(x0), f(x1)
    for _ in range(max_iterations):
        if f1 == 0:
            return x1
        denominator = f1 - f0
        if denominator == 0:
            raise ValueError(
                f"Denominator is zero: f has the same value {f1} at {x0} and {x1}. "
                "Try different starting points."
            )
        x2 = x1 - f1 * (x1 - x0) / denominator
        f2 = f(x2)
        if not (np.isfinite(x2) and np.isfinite(f2)):
            raise ValueError(f"The iteration left the domain of f: f({x2}) = {f2}.")
        # Beyond 4 rounding units of x2 no step can be trusted to get shorter.
        if np.abs(x2 - x1) < tol + 4 * EPS * np.abs(x2):
            if _root_is_near(f, x2, f2, tol):
                return x2
            if x2 == x1:
                raise ValueError(
                    f"The iteration is stuck at {x2}, which is not a root: f = {f2} "
                    "there. Try starting points closer to the root."
                )
        x0, f0, x1, f1 = x1, f1, x2, f2
    raise ValueError(
        "Secant method did not converge within the maximum number of iterations."
    )


def _root_is_near(f: Callable[[float], float], x: float, fx: float, tol: float) -> bool:
    """
    Check that f(x) is small for the slope that f has at x.

    The last secant may join two distant points and be steep where f is flat, so
    a short step proves nothing. Measure the slope over a short distance h
    instead: the root is about |fx| / |slope| away, and that must be at most 10 h.
    """
    h = max(tol, np.sqrt(EPS) * np.abs(x))
    return bool(np.abs(fx) <= 10 * np.abs(f(x + h) - fx))
