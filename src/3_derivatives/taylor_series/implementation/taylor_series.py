from typing import Callable
import numpy as np


def taylor_series(
    f: Callable[[float], float],
    a: float,
    n: int,
    x: float,
    derivatives: Callable[[np.ndarray], np.ndarray],
) -> float:
    """
    Evaluate the first n terms of the Taylor series of f around a.

    Args:
        f: The function being approximated. It only documents the call and is
            never evaluated; all information comes from ``derivatives``.
        a: Centre of the expansion.
        n: Number of terms. The polynomial has degree n - 1.
        x: The point, or an array of points, at which to evaluate it.
        derivatives: Receives the array of orders 0, 1, ..., n - 1 and returns
            the derivatives of those orders at a. Order 0 is f(a) itself.

    Returns:
        The value of the Taylor polynomial at each x; 0 for n = 0.

    Raises:
        ValueError: If n is negative.
    """
    if n < 0:
        raise ValueError(f"The number of terms cannot be negative, got {n}.")
    k = np.arange(n)
    distance = np.float64(1) * np.asarray(x) - a
    # Build (x - a)^k / k! as the running product of (x - a) / 1, (x - a) / 2, ...
    # Powers and factorials taken separately overflow long before their quotient.
    factors = np.ones(np.shape(distance) + (n,), dtype=np.result_type(distance))
    factors[..., 1:] = distance[..., np.newaxis] / k[1:]
    terms = derivatives(k) * np.cumprod(factors, axis=-1)
    return np.sum(terms, axis=-1)
