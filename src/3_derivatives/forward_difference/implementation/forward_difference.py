# forward_difference.py
from typing import Callable
import numpy as np


def forward_difference(f: Callable[[float], float], x: float, h: float = 1e-5) -> float:
    """
    Approximate f'(x) by the slope between x and x + h.

    Args:
        f: The function to differentiate.
        x: The point, or an array of points if f accepts arrays.
        h: The step. The error is about h * f''(x) / 2 plus rounding errors
            proportional to 1 / h.

    Returns:
        The estimated derivative at each x.

    Raises:
        ValueError: If h is so small that x + h rounds to x.
    """
    x = np.float64(1) * x  # double precision, also for int and float32 input
    x_ahead = x + h
    step = x_ahead - x  # the step really taken: x + h is rounded
    if np.any(step == 0):
        raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
    return (f(x_ahead) - f(x)) / step


def forward_difference_gradient(
    f: Callable[[np.ndarray], float], x: np.ndarray, h: float = 1e-5
) -> np.ndarray:
    """
    Approximate the gradient of f at x with n + 1 function values.

    Args:
        f: A function of an array that returns one number.
        x: The point, an array of any shape.
        h: The step made in one coordinate at a time.

    Returns:
        The partial derivatives, in an array of the same shape as x.

    Raises:
        ValueError: If h is so small that adding it to a coordinate has no effect.
    """
    x = np.asarray(x, dtype=float)  # integer input would truncate x + h
    fx = f(x)
    gradient = np.zeros_like(x)
    for i in np.ndindex(x.shape):
        x_ahead = x.copy()
        x_ahead[i] += h
        step = x_ahead[i] - x[i]
        if step == 0:
            raise ValueError(f"The step h = {h} is lost in x + h. Use a larger h.")
        gradient[i] = (f(x_ahead) - fx) / step
    return gradient
