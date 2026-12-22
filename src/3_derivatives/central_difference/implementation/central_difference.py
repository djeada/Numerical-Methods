# central_difference.py
from typing import Callable
import numpy as np


def central_difference(f: Callable[[float], float], x: float, h: float = 1e-5) -> float:
    """
    Approximate f'(x) by the slope between x - h and x + h.

    Args:
        f: The function to differentiate.
        x: The point, or an array of points if f accepts arrays.
        h: The step. The error is about h**2 * f'''(x) / 6 plus rounding errors
            proportional to 1 / h.

    Returns:
        The estimated derivative at each x.

    Raises:
        ValueError: If h is so small that x + h and x - h round to x.
    """
    x = np.float64(1) * x  # double precision, also for int and float32 input
    x_ahead, x_behind = x + h, x - h
    width = x_ahead - x_behind  # not quite 2h, because both points are rounded
    if np.any(width == 0):
        raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
    return (f(x_ahead) - f(x_behind)) / width


def central_difference_gradient(
    f: Callable[[np.ndarray], float], x: np.ndarray, h: float = 1e-5
) -> np.ndarray:
    """
    Approximate the gradient of f at x with 2n function values.

    Args:
        f: A function of an array that returns one number.
        x: The point, an array of any shape.
        h: The step made in one coordinate at a time.

    Returns:
        The partial derivatives, in an array of the same shape as x.

    Raises:
        ValueError: If h is so small that adding it to a coordinate has no effect.
    """
    x = np.asarray(x, dtype=float)  # integer input would truncate x + h and x - h
    gradient = np.zeros_like(x)
    for i in np.ndindex(x.shape):
        x_ahead, x_behind = x.copy(), x.copy()
        x_ahead[i] += h
        x_behind[i] -= h
        width = x_ahead[i] - x_behind[i]
        if width == 0:
            raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
        gradient[i] = (f(x_ahead) - f(x_behind)) / width
    return gradient
